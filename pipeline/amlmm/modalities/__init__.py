"""Pluggable multimodal witness interfaces for future non-tabular clinical inputs.

Provides standardized, desktop-safe (pure NumPy/SciPy, zero heavy DL runtime dependency at
inference) interfaces aligned with `amlmm.agent.AgentResult` and `amlmm.ledger.Ledger`:

  - `vcf_fusion_ingest`: VAF-aware `.vcf`/`.maf` somatic DNA variant parser + Arriba/STAR-Fusion
    RNA-seq cytogenetic fusion ingestor (emits `domain="genetic"` deterministic facts).
  - `morphology_witness`: Bone marrow smear WSI/patch-bag Gated Attention-MIL witness over
    pretrained pathology foundation embeddings (UNI / Virchow / Phikon / CTransPath).
  - `flow_witness`: Raw flow cytometry (`.fcs` / event cloud) DeepSets / Set-Attention +
    immunophenotypic gating witness (blast %, APL screen, LSC enrichment, MRD LAIP, control gate).
"""

from .vcf_fusion_ingest import (
    parse_vcf_variants,
    parse_maf_variants,
    parse_fusions_tsv,
    build_genetic_witness_result,
)
from .morphology_witness import (
    GatedAttentionMILNumpy,
    MorphologyWitness,
    run_morphology_witness,
)
from .flow_witness import (
    read_fcs_events,
    DeepSetsFlowNumpy,
    FlowCytometryWitness,
    run_flow_witness,
)

__all__ = [
    "parse_vcf_variants",
    "parse_maf_variants",
    "parse_fusions_tsv",
    "build_genetic_witness_result",
    "GatedAttentionMILNumpy",
    "MorphologyWitness",
    "run_morphology_witness",
    "read_fcs_events",
    "DeepSetsFlowNumpy",
    "FlowCytometryWitness",
    "run_flow_witness",
]
