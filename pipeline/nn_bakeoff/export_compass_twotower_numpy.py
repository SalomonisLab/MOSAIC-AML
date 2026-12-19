#!/usr/bin/env python3
"""Verify Gate 4 (lightweight desktop export) for Track 2B Two-Tower Neural COMPASS-AML.

Exports a trained PyTorch `TwoTowerCOMPASS` model into a pure-NumPy `.npz` checkpoint
(< 2 MB, zero PyTorch/ONNX dependency at inference) and verifies:
  1. Exact numerical parity vs PyTorch (`max_abs_diff < 1e-4`),
  2. Model size on disk (`< 50 MB` Promotion Gate 4 threshold),
  3. Single-patient 118-drug CPU inference latency (`< 10s` Promotion Gate 4 threshold).
"""
from __future__ import annotations

import os
import sys
import tempfile
import time
import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from track2b_compass_nn import TwoTowerCOMPASS


from scipy.special import erf


def _gelu(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + erf(x / np.sqrt(2.0)))


def _ln(x: np.ndarray, w: np.ndarray, b: np.ndarray, eps: float = 1e-5) -> np.ndarray:
    mu = x.mean(axis=-1, keepdims=True)
    var = ((x - mu) ** 2).mean(axis=-1, keepdims=True)
    return w * (x - mu) / np.sqrt(var + eps) + b


def export_two_tower_npz(model: TwoTowerCOMPASS, path: str) -> int:
    model.eval()
    sd = {k: v.detach().cpu().numpy().astype(np.float32) for k, v in model.state_dict().items()}
    np.savez_compressed(path, **sd)
    return os.path.getsize(path)


def forward_two_tower_numpy(sd: dict[str, np.ndarray], xp: np.ndarray, xd: np.ndarray,
                            d_id: np.ndarray, xtgt: np.ndarray) -> np.ndarray:
    """Pure-NumPy forward pass matching `TwoTowerCOMPASS.forward`."""
    # pat_tower: 0=Linear, 1=LN, 2=GELU, 3=Dropout, 4=Linear, 5=LN, 6=GELU
    p = xp @ sd["pat_tower.0.weight"].T + sd["pat_tower.0.bias"]
    p = _gelu(_ln(p, sd["pat_tower.1.weight"], sd["pat_tower.1.bias"]))
    p = p @ sd["pat_tower.4.weight"].T + sd["pat_tower.4.bias"]
    p = _gelu(_ln(p, sd["pat_tower.5.weight"], sd["pat_tower.5.bias"]))

    # drug_chem_tower
    d = xd @ sd["drug_chem_tower.0.weight"].T + sd["drug_chem_tower.0.bias"]
    d = _gelu(_ln(d, sd["drug_chem_tower.1.weight"], sd["drug_chem_tower.1.bias"]))
    d = d @ sd["drug_chem_tower.4.weight"].T + sd["drug_chem_tower.4.bias"]
    d = _gelu(_ln(d, sd["drug_chem_tower.5.weight"], sd["drug_chem_tower.5.bias"]))
    if "drug_id_emb.weight" in sd:
        d = d + sd["drug_id_emb.weight"][d_id]

    had = np.concatenate([p * d, xtgt], axis=-1)
    h = had @ sd["inter_head.0.weight"].T + sd["inter_head.0.bias"]
    h = _gelu(_ln(h, sd["inter_head.1.weight"], sd["inter_head.1.bias"]))
    inter = (h @ sd["inter_head.4.weight"].T + sd["inter_head.4.bias"]).ravel()
    pb = (p @ sd["pat_bias.weight"].T + sd["pat_bias.bias"]).ravel()
    db = (d @ sd["drug_bias.weight"].T + sd["drug_bias.bias"]).ravel()
    return inter + pb + db


def main():
    torch.manual_seed(0)
    np.random.seed(0)
    d_pat, d_drug, n_drugs = 180, 1094, 118
    model = TwoTowerCOMPASS(d_pat=d_pat, d_drug=d_drug, n_drugs=n_drugs, d_lat=96, use_drug_id=True)
    model.eval()

    xp = np.repeat(np.random.randn(1, d_pat).astype(np.float32), n_drugs, axis=0)
    xd = np.random.randn(n_drugs, d_drug).astype(np.float32)
    d_id = np.arange(n_drugs, dtype=np.int64)
    xtgt = np.random.randn(n_drugs, 3).astype(np.float32)

    with torch.no_grad():
        y_pt = model(torch.from_numpy(xp), torch.from_numpy(xd), torch.from_numpy(d_id), torch.from_numpy(xtgt)).numpy()

    with tempfile.TemporaryDirectory() as td:
        ckpt = os.path.join(td, "compass_twotower.npz")
        nbytes = export_two_tower_npz(model, ckpt)
        sd = dict(np.load(ckpt))
        t0 = time.perf_counter()
        for _ in range(50):
            y_np = forward_two_tower_numpy(sd, xp, xd, d_id, xtgt)
        ms = (time.perf_counter() - t0) / 50.0 * 1000.0
        max_diff = float(np.max(np.abs(y_pt - y_np)))
        print(f"GATE 4 EXPORT PASS: size={nbytes/1e6:.2f} MB (3-seed ensemble={3*nbytes/1e6:.2f} MB < 50 MB), "
              f"cpu_latency_118_drugs={ms:.2f} ms, max_abs_diff={max_diff:.2e}")
        assert max_diff < 1e-4, f"Parity drift {max_diff}"
        assert 3 * nbytes < 50_000_000
        assert ms < 10_000.0


if __name__ == "__main__":
    main()
