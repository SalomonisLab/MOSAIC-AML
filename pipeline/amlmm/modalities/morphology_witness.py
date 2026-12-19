"""Bone marrow smear / aspirate morphology witness interface (Pathology Foundation ViT + Attention-MIL).

Designed so trained PyTorch Gated Attention-MIL weights (over frozen UNI / Virchow / Phikon /
CTransPath patch embeddings) can be exported to lightweight pure-NumPy `.npz` checkpoints
(<5 MB) and executed inside the MOSAIC desktop app with zero PyTorch runtime dependency.

Architecture (Ilse et al., ICML 2018):
  - Patch embeddings H: (N_patches, D_in), e.g., D_in = 1024 (UNI) or 768 (Phikon/CTransPath)
  - Instance projection: h_k = GELU(LayerNorm(H_k W_proj + b_proj))    in R^{D_hid}
  - Gated attention:     a_k = softmax( w_a^T (tanh(V h_k) * sigmoid(U h_k)) )
  - Slide embedding:     z   = sum_k a_k h_k
  - Multi-task heads:
      * Subtype probabilities (APL_t15_17, monocytic_M4_M5, erythroid_M6, mds_dysplastic, aml_nos)
      * Morphological blast percentage regression (0..100%)
"""
from __future__ import annotations

from typing import Any
import numpy as np

from ..agent import AgentResult

MORPHOLOGY_SUBTYPES = [
    "APL",            # Hypergranular / faggot cells / Auer rods -> urgent t(15;17) FISH!
    "Monocytic",      # M4/M5 monoblasts / promonocytes (BCL2-low / Venetoclax resistance risk)
    "Erythroid",      # Pure erythroid / M6 (frequently TP53-mutated)
    "MDS_Dysplastic", # Multilineage dysplasia -> secondary / MDS-related AML (CPX-351 eligible)
    "AML_Primitive",  # Myeloblastic M0/M1/M2
]


def _gelu(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + np.tanh(np.sqrt(2.0 / np.pi) * (x + 0.044715 * np.power(x, 3))))


def _sigmoid(x: np.ndarray) -> np.ndarray:
    x = np.clip(x, -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(-x))


def _softmax(x: np.ndarray, axis: int = -1) -> np.ndarray:
    m = np.max(x, axis=axis, keepdims=True)
    e = np.exp(x - m)
    return e / np.maximum(e.sum(axis=axis, keepdims=True), 1e-12)


def _layer_norm(x: np.ndarray, gamma: np.ndarray, beta: np.ndarray, eps: float = 1e-5) -> np.ndarray:
    mu = x.mean(axis=-1, keepdims=True)
    var = ((x - mu) ** 2).mean(axis=-1, keepdims=True)
    return gamma * (x - mu) / np.sqrt(var + eps) + beta


class GatedAttentionMILNumpy:
    """Pure-NumPy Gated Attention-MIL forward pass for lightweight desktop deployment."""

    def __init__(self, weights: dict[str, np.ndarray], subtype_labels: list[str] | None = None,
                 encoder_name: str = "UNI-ViT-L/16", cv_permutation_p: float | None = None):
        self.weights = {k: np.asarray(v, dtype=np.float32) for k, v in weights.items()}
        self.subtype_labels = list(subtype_labels or MORPHOLOGY_SUBTYPES)
        self.encoder_name = encoder_name
        self.cv_permutation_p = cv_permutation_p

    @classmethod
    def init_prototype(cls, d_in: int = 1024, d_hid: int = 128, d_attn: int = 64,
                       seed: int = 0, encoder_name: str = "UNI-ViT-L/16") -> "GatedAttentionMILNumpy":
        """Initialize an untrained prototype checkpoint for schema/integration testing."""
        rng = np.random.RandomState(seed)
        n_cls = len(MORPHOLOGY_SUBTYPES)
        w = {
            "W_proj": (rng.randn(d_in, d_hid) / np.sqrt(d_in)).astype(np.float32),
            "b_proj": np.zeros(d_hid, dtype=np.float32),
            "ln_gamma": np.ones(d_hid, dtype=np.float32),
            "ln_beta": np.zeros(d_hid, dtype=np.float32),
            "V_attn": (rng.randn(d_hid, d_attn) / np.sqrt(d_hid)).astype(np.float32),
            "b_V": np.zeros(d_attn, dtype=np.float32),
            "U_attn": (rng.randn(d_hid, d_attn) / np.sqrt(d_hid)).astype(np.float32),
            "b_U": np.zeros(d_attn, dtype=np.float32),
            "w_attn": (rng.randn(d_attn, 1) / np.sqrt(d_attn)).astype(np.float32),
            "W_cls": (rng.randn(d_hid, n_cls) / np.sqrt(d_hid)).astype(np.float32),
            "b_cls": np.zeros(n_cls, dtype=np.float32),
            "W_blast": (rng.randn(d_hid, 1) / np.sqrt(d_hid)).astype(np.float32),
            "b_blast": np.array([0.0], dtype=np.float32),
        }
        return cls(w, subtype_labels=MORPHOLOGY_SUBTYPES, encoder_name=encoder_name, cv_permutation_p=None)

    def save_npz(self, path: str) -> None:
        np.savez_compressed(
            path,
            **self.weights,
            subtype_labels=np.asarray(self.subtype_labels, dtype=object),
            encoder_name=np.asarray([self.encoder_name], dtype=object),
        )

    @classmethod
    def load_npz(cls, path: str, cv_permutation_p: float | None = None) -> "GatedAttentionMILNumpy":
        d = np.load(path, allow_pickle=True)
        labels = [str(x) for x in d["subtype_labels"]] if "subtype_labels" in d else MORPHOLOGY_SUBTYPES
        enc = str(d["encoder_name"][0]) if "encoder_name" in d else "unknown"
        w = {k: d[k] for k in d.files if k not in ("subtype_labels", "encoder_name")}
        return cls(w, subtype_labels=labels, encoder_name=enc, cv_permutation_p=cv_permutation_p)

    def predict_bag(self, patch_embeddings: np.ndarray, top_k_patches: int = 8) -> dict[str, Any]:
        H = np.asarray(patch_embeddings, dtype=np.float32)
        if H.ndim != 2 or H.shape[0] < 1:
            raise ValueError(f"Expected (N_patches, D) patch embeddings, got shape {H.shape}")
        w = self.weights
        if H.shape[1] != w["W_proj"].shape[0]:
            raise ValueError(f"Embedding dim {H.shape[1]} != model expected {w['W_proj'].shape[0]}")

        h = _gelu(_layer_norm(H @ w["W_proj"] + w["b_proj"], w["ln_gamma"], w["ln_beta"]))
        v = np.tanh(h @ w["V_attn"] + w["b_V"])
        u = _sigmoid(h @ w["U_attn"] + w["b_U"])
        logits_a = ((v * u) @ w["w_attn"]).ravel()
        attn = _softmax(logits_a, axis=0)
        z = (attn[:, None] * h).sum(axis=0)

        cls_logits = z @ w["W_cls"] + w["b_cls"]
        probs = _softmax(cls_logits, axis=0)
        blast_pct = float(_sigmoid(z @ w["W_blast"] + w["b_blast"])[0] * 100.0)

        top_idx = np.argsort(attn)[::-1][:min(top_k_patches, len(attn))]
        top_cls_i = int(np.argmax(probs))
        return {
            "encoder": self.encoder_name,
            "n_patches": int(H.shape[0]),
            "predicted_subtype": self.subtype_labels[top_cls_i],
            "subtype_probabilities": {
                lab: round(float(p), 4) for lab, p in zip(self.subtype_labels, probs)
            },
            "predicted_blast_pct": round(blast_pct, 1),
            "top_attended_patches": [
                {"patch_index": int(i), "attention_weight": round(float(attn[i]), 5)}
                for i in top_idx
            ],
            "attention_entropy_norm": round(
                float(-np.sum(attn * np.log(np.clip(attn, 1e-12, 1.0))) / max(np.log(len(attn)), 1e-12)),
                4,
            ),
        }


class MorphologyWitness:
    """High-level wrapper connecting a bone-marrow smear slide/patch bag to the MOSAIC Ledger."""

    def __init__(self, mil_model: GatedAttentionMILNumpy, calibrated: bool = False):
        self.model = mil_model
        self.calibrated = bool(calibrated)

    def evaluate(self, patch_embeddings: np.ndarray, slide_id: str = "bm_smear") -> AgentResult:
        pred = self.model.predict_bag(patch_embeddings)
        sub = pred["predicted_subtype"]
        prob = pred["subtype_probabilities"][sub]
        apl_p = pred["subtype_probabilities"].get("APL", 0.0)

        val_claims = []
        notes = [
            f"BM smear ({slide_id}, {pred['n_patches']} patches via {pred['encoder']}): "
            f"top morphology={sub} (p={prob:.2f}), estimated blasts={pred['predicted_blast_pct']:.1f}%."
        ]
        if not self.calibrated:
            notes.append("PROTOTYPE UNTRAINED WEIGHTS: morphology witness requires WSI cohort training before clinical voting.")
        if apl_p >= 0.35 and self.calibrated:
            notes.append(f"APL morphological alert (p={apl_p:.2f}): expedite PML::RARA FISH/RT-PCR and evaluate ATRA.")

        evidence = {
            "status": "ok",
            "slide_id": slide_id,
            "calibrated": self.calibrated,
            "patient_prediction": sub if self.calibrated else None,
            # Arbiter only lets a predictive witness vote when cohort_permutation_p < 0.05!
            "cohort_permutation_p": self.model.cv_permutation_p if self.calibrated else 1.0,
            **pred,
            "validation_claims": val_claims,
            "descriptive_context": notes,
        }
        opinion = {
            "reliability_weight": 0.75 if self.calibrated else 0.0,
            "confidence": round(float(prob), 3) if self.calibrated else 0.0,
            "summary": notes[0],
        }
        return AgentResult(
            name="bm_morphology_mil",
            domain="predictive",
            grounding="classifier_call",
            independence="independent",
            status="ok",
            evidence=evidence,
            opinion=opinion,
        )


def run_morphology_witness(patch_embeddings: np.ndarray, model: GatedAttentionMILNumpy | None = None,
                           calibrated: bool = False, slide_id: str = "bm_smear") -> AgentResult:
    """Convenience entry point to evaluate a bone marrow smear embedding bag."""
    if model is None:
        model = GatedAttentionMILNumpy.init_prototype(d_in=int(np.asarray(patch_embeddings).shape[1]))
    return MorphologyWitness(model, calibrated=calibrated).evaluate(patch_embeddings, slide_id=slide_id)
