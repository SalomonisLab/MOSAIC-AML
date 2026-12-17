"""Pure-NumPy runtime inference (and optional PyTorch GPU trainer) for COMPASS-AML Two-Tower NN.

Design goal (Promotion Gate 4):
  * Training uses PyTorch CUDA + RDKit Morgan fingerprints inside the isolated `mosaic-nn-venv`.
  * Inference uses ONLY NumPy + SciPy (`scipy.special.erf`), requiring ZERO PyTorch, ZERO RDKit,
    and ZERO ONNX Runtime in the shipped Electron desktop Python bundle (~3.5 MB weights, <5 ms/patient).
"""
from __future__ import annotations

import hashlib
import os
import numpy as np
from scipy.special import erf


def _gelu(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + erf(x / np.sqrt(2.0)))


def _ln(x: np.ndarray, w: np.ndarray, b: np.ndarray, eps: float = 1e-5) -> np.ndarray:
    mu = x.mean(axis=-1, keepdims=True)
    var = ((x - mu) ** 2).mean(axis=-1, keepdims=True)
    return w * (x - mu) / np.sqrt(var + eps) + b


class TwoTowerEnsembleNumpy:
    """Pure-NumPy multi-seed Two-Tower Bilinear COMPASS-AML predictor (pickle-safe, zero DL deps)."""

    def __init__(
        self,
        seeds: list[dict[str, np.ndarray]],
        drug_index: dict[str, int],
        X_drug: np.ndarray,
        p_mean: np.ndarray,
        p_scale: np.ndarray,
        t_mean: np.ndarray,
        t_scale: np.ndarray,
        weight: float = 0.50,
    ):
        self.seeds = [{k: np.asarray(v, dtype=np.float32) for k, v in sd.items()} for sd in seeds]
        self.drug_index = dict(drug_index)
        self.X_drug = np.asarray(X_drug, dtype=np.float32)
        self.p_mean = np.asarray(p_mean, dtype=np.float32)
        self.p_scale = np.where(np.asarray(p_scale, dtype=np.float32) == 0, 1.0, np.asarray(p_scale, dtype=np.float32))
        self.t_mean = np.asarray(t_mean, dtype=np.float32)
        self.t_scale = np.where(np.asarray(t_scale, dtype=np.float32) == 0, 1.0, np.asarray(t_scale, dtype=np.float32))
        self.weight = float(weight)
        self._pat_cache = None
        self._precompute_drug_latents()

    def _precompute_drug_latents(self) -> None:
        """Precompute static drug embeddings & biases per seed for <5 ms CPU inference."""
        self._drug_lat = []
        self._drug_bias = []
        n_d = self.X_drug.shape[0]
        d_ids = np.arange(n_d, dtype=np.int64)
        for sd in self.seeds:
            d = self.X_drug @ sd["drug_chem_tower.0.weight"].T + sd["drug_chem_tower.0.bias"]
            d = _gelu(_ln(d, sd["drug_chem_tower.1.weight"], sd["drug_chem_tower.1.bias"]))
            d = d @ sd["drug_chem_tower.4.weight"].T + sd["drug_chem_tower.4.bias"]
            d = _gelu(_ln(d, sd["drug_chem_tower.5.weight"], sd["drug_chem_tower.5.bias"]))
            if "drug_id_emb.weight" in sd:
                d = d + sd["drug_id_emb.weight"][d_ids]
            db = (d @ sd["drug_bias.weight"].T + sd["drug_bias.bias"]).ravel().astype(np.float32)
            self._drug_lat.append(d.astype(np.float32))
            self._drug_bias.append(db)

    def __getstate__(self):
        """Strip static drug-tower weights & raw Morgan fingerprint matrix once `_drug_lat` and
        `_drug_bias` are precomputed, saving ~4 MB in the shipped desktop pickle with zero loss."""
        if not hasattr(self, "_drug_lat") or len(self._drug_lat) != len(self.seeds):
            self._precompute_drug_latents()
        slim_seeds = [
            {k: v for k, v in sd.items()
             if not k.startswith("drug_chem_tower.") and not k.startswith("drug_id_emb.") and not k.startswith("drug_bias.")}
            for sd in self.seeds
        ]
        return {
            "seeds": slim_seeds,
            "drug_index": self.drug_index,
            "p_mean": self.p_mean,
            "p_scale": self.p_scale,
            "t_mean": self.t_mean,
            "t_scale": self.t_scale,
            "weight": self.weight,
            "_drug_lat": self._drug_lat,
            "_drug_bias": self._drug_bias,
        }

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._pat_cache = None
        if not hasattr(self, "_drug_lat") or len(self._drug_lat) != len(self.seeds):
            self._precompute_drug_latents()

    def _patient_latents(self, Xp: np.ndarray, rows: np.ndarray):
        """Compute (and cache by content digest — NEVER id(Xp)) per-seed patient latents & biases.
        Eliminates CPython address-reuse cross-patient cache poisoning (Round 7 C4)."""
        rows_arr = np.asarray(rows, dtype=np.int64)
        xp_raw = np.nan_to_num(np.asarray(Xp[rows_arr], dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        if xp_raw.shape[1] != self.p_mean.shape[0]:
            import warnings
            warnings.warn(
                "TwoTowerEnsembleNumpy feature dimension mismatch: got %d, expected %d; falling back to linear."
                % (xp_raw.shape[1], self.p_mean.shape[0]),
                RuntimeWarning,
            )
            return None
        cache_key = (xp_raw.shape, hashlib.blake2b(xp_raw.tobytes(), digest_size=16).digest())
        cache = getattr(self, "_pat_cache", None)
        if cache is not None and cache[0] == cache_key:
            return cache[1]
        xp = np.clip((xp_raw - self.p_mean) / self.p_scale, -5.0, 5.0)
        latents = []
        for sd in self.seeds:
            p = xp @ sd["pat_tower.0.weight"].T + sd["pat_tower.0.bias"]
            p = _gelu(_ln(p, sd["pat_tower.1.weight"], sd["pat_tower.1.bias"]))
            p = p @ sd["pat_tower.4.weight"].T + sd["pat_tower.4.bias"]
            p = _gelu(_ln(p, sd["pat_tower.5.weight"], sd["pat_tower.5.bias"]))
            pb = (p @ sd["pat_bias.weight"].T + sd["pat_bias.bias"]).ravel().astype(np.float32)
            latents.append((p.astype(np.float32), pb))
        self._pat_cache = (cache_key, latents)
        return latents

    def predict_drug(self, Xp: np.ndarray, rows: np.ndarray, T: np.ndarray, drug: str) -> np.ndarray | None:
        """Predict sensitivity scores for `drug` on patient rows `rows` with target features `T` (n x 3)."""
        d_idx = self.drug_index.get(drug)
        if d_idx is None:
            return None
        pat_latents = self._patient_latents(Xp, rows)
        if pat_latents is None:
            return None
        xt_raw = np.nan_to_num(np.asarray(T, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        xt = np.clip((xt_raw - self.t_mean) / self.t_scale, -5.0, 5.0)

        out = np.zeros(len(rows), dtype=np.float64)
        n_s = len(self.seeds)
        for s_i, sd in enumerate(self.seeds):
            p, pb = pat_latents[s_i]
            d_vec = self._drug_lat[s_i][d_idx]
            db = self._drug_bias[s_i][d_idx]
            had = np.concatenate([p * d_vec[None, :], xt], axis=-1)
            h = had @ sd["inter_head.0.weight"].T + sd["inter_head.0.bias"]
            h = _gelu(_ln(h, sd["inter_head.1.weight"], sd["inter_head.1.bias"]))
            inter = (h @ sd["inter_head.4.weight"].T + sd["inter_head.4.bias"]).ravel()
            out += (inter + pb + db) / n_s
        return out


def fit_two_tower_numpy(
    long_tr,
    Xp: np.ndarray,
    row_of: dict[str, int],
    drugs: list[str],
    tgt_map: dict[str, np.ndarray],
    X_drug: np.ndarray,
    drug_index: dict[str, int],
    seeds: tuple[int, ...] = (0, 1, 2),
    epochs: int = 40,
    weight: float = 0.50,
) -> TwoTowerEnsembleNumpy | None:
    """Train PyTorch Two-Tower ensemble strictly on `long_tr` and return pure-NumPy `TwoTowerEnsembleNumpy`.

    Returns None gracefully if PyTorch is not installed (e.g., training in minimal base Python).
    """
    try:
        import torch
        import torch.nn as nn
        import torch.nn.functional as F_nn
        from scipy.stats import spearmanr
        from sklearn.preprocessing import StandardScaler
    except ImportError:
        return None

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    class _TwoTower(nn.Module):
        def __init__(self, d_pat: int, d_drug: int, n_drugs: int, d_lat: int = 96, dropout: float = 0.40):
            super().__init__()
            self.pat_tower = nn.Sequential(
                nn.Linear(d_pat, 256), nn.LayerNorm(256), nn.GELU(), nn.Dropout(dropout),
                nn.Linear(256, d_lat), nn.LayerNorm(d_lat), nn.GELU(),
            )
            self.drug_chem_tower = nn.Sequential(
                nn.Linear(d_drug, 192), nn.LayerNorm(192), nn.GELU(), nn.Dropout(dropout * 0.75),
                nn.Linear(192, d_lat), nn.LayerNorm(d_lat), nn.GELU(),
            )
            self.drug_id_emb = nn.Embedding(n_drugs, d_lat)
            nn.init.normal_(self.drug_id_emb.weight, std=0.05)
            self.pat_bias = nn.Linear(d_lat, 1)
            self.drug_bias = nn.Linear(d_lat, 1)
            self.inter_head = nn.Sequential(
                nn.Linear(d_lat + 3, 64), nn.LayerNorm(64), nn.GELU(), nn.Dropout(dropout * 0.5),
                nn.Linear(64, 1),
            )

        def forward(self, xp, xd, d_id, xtgt):
            p = self.pat_tower(xp)
            d = self.drug_chem_tower(xd) + self.drug_id_emb(d_id)
            inter = self.inter_head(torch.cat([p * d, xtgt], dim=-1)).squeeze(-1)
            return inter + self.pat_bias(p).squeeze(-1) + self.drug_bias(d).squeeze(-1)

    sub = long_tr[long_tr["sens"].notna() & long_tr["inhibitor"].isin(drug_index)].copy()
    sub = sub[sub["specimen"].isin(row_of)].reset_index(drop=True)
    if len(sub) < 500:
        return None

    # Internal donor-grouped 85/15 early stopping strictly inside `long_tr` BEFORE fitting scalers (zero val leak)
    subs = np.array(sorted(sub["subject"].unique()))
    rng = np.random.RandomState(42)
    perm = rng.permutation(len(subs))
    val_subs = set(subs[perm[:max(1, int(0.15 * len(subs)))]])
    is_val = sub["subject"].isin(val_subs).values
    tr_i = np.where(~is_val)[0]
    va_i = np.where(is_val)[0]

    p_rows = np.array([row_of[s] for s in sub["specimen"]], dtype=np.int64)
    d_ids = np.array([drug_index[dr] for dr in sub["inhibitor"]], dtype=np.int64)
    y_all = sub["sens"].values.astype(np.float32)

    tr_spec_rows = sorted({int(p_rows[k]) for k in tr_i})
    Xp_clean = np.nan_to_num(np.asarray(Xp, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
    p_sc = StandardScaler().fit(Xp_clean[tr_spec_rows])
    Xp_s = np.clip(p_sc.transform(Xp_clean), -5.0, 5.0).astype(np.float32)

    Xtgt = np.zeros((len(sub), 3), dtype=np.float32)
    for dr, idxs in sub.groupby("inhibitor").groups.items():
        T = tgt_map.get(dr)
        if T is not None:
            pos = np.asarray(idxs, dtype=int)
            Xtgt[pos] = np.nan_to_num(T[p_rows[pos]], nan=0.0, posinf=0.0, neginf=0.0)
    t_sc = StandardScaler().fit(Xtgt[tr_i])
    Xtgt_s = np.clip(t_sc.transform(Xtgt), -5.0, 5.0).astype(np.float32)

    Xp_t = torch.from_numpy(Xp_s).to(device)
    Xd_t = torch.from_numpy(np.asarray(X_drug, dtype=np.float32)).to(device)
    pr_all_t = torch.from_numpy(p_rows).to(device)
    di_all_t = torch.from_numpy(d_ids).to(device)
    tg_all_t = torch.from_numpy(Xtgt_s).to(device)
    y_all_t = torch.from_numpy(y_all).to(device)

    va_pr, va_di, va_tg, va_y = pr_all_t[va_i], di_all_t[va_i], tg_all_t[va_i], y_all[va_i]
    pat_to_rows: dict[int, list[int]] = {}
    for k in tr_i:
        pat_to_rows.setdefault(int(p_rows[k]), []).append(int(k))
    pat_keys = list(pat_to_rows.keys())
    pat_tensors = {pk: torch.tensor(rl, dtype=torch.long, device=device) for pk, rl in pat_to_rows.items()}

    exported_seeds = []
    for sd in seeds:
        np.random.seed(sd * 13 + 7)
        torch.manual_seed(sd * 13 + 7)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(sd * 13 + 7)

        net = _TwoTower(Xp_s.shape[1], X_drug.shape[1], len(drug_index), d_lat=96, dropout=0.40).to(device)
        opt = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=2e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

        best_r, best_state = -9.0, None
        rng_ep = np.random.RandomState(sd + 100)
        for ep in range(epochs):
            net.train()
            rng_ep.shuffle(pat_keys)
            for b0 in range(0, len(pat_keys), 16):
                b_idx = torch.cat([pat_tensors[pk] for pk in pat_keys[b0:b0 + 16]])
                pr_b, di_b, tg_b, y_b = pr_all_t[b_idx], di_all_t[b_idx], tg_all_t[b_idx], y_all_t[b_idx]
                pred_b = net(Xp_t[pr_b], Xd_t[di_b], di_b, tg_b)
                l_hub = F_nn.huber_loss(pred_b, y_b, delta=1.0)
                same_p = pr_b.unsqueeze(1) == pr_b.unsqueeze(0)
                dy = y_b.unsqueeze(1) - y_b.unsqueeze(0)
                m_rk = same_p & (dy > 0.25)
                l_rk = F_nn.softplus(-(pred_b.unsqueeze(1) - pred_b.unsqueeze(0))[m_rk]).mean() if m_rk.sum() > 0 else pred_b.new_tensor(0.0)
                loss = l_hub + 0.35 * l_rk
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 4 == 0 or ep == epochs - 1:
                net.eval()
                with torch.no_grad():
                    vp = net(Xp_t[va_pr], Xd_t[va_di], va_di, va_tg).cpu().numpy()
                rv = float(spearmanr(va_y, vp).statistic)
                if np.isfinite(rv) and rv > best_r:
                    best_r = rv
                    best_state = {k: v.detach().cpu().numpy().astype(np.float32) for k, v in net.state_dict().items()}
        if best_state is None:
            best_state = {k: v.detach().cpu().numpy().astype(np.float32) for k, v in net.state_dict().items()}
        exported_seeds.append(best_state)

    return TwoTowerEnsembleNumpy(
        seeds=exported_seeds,
        drug_index=drug_index,
        X_drug=X_drug,
        p_mean=p_sc.mean_,
        p_scale=p_sc.scale_,
        t_mean=t_sc.mean_,
        t_scale=t_sc.scale_,
        weight=weight,
    )
