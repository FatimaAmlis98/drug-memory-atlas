"""How far could the sequencing-batch confound move the GSE145356 persistence result?

The treatment effect (CPT-11 DTP vs CTRL) is measured in batch A and the withdrawal effect
(CPT-11 regrowth vs DMSO) in batch B. Within-batch contrasts cancel an additive batch shift (D4),
but not a batch x treatment interaction, for example batch B compressing or stretching fold changes.
Batch is fully confounded with condition, so the interaction cannot be estimated. This script bounds it
with the other batch-B arms, projected onto the same batch-A DTP signature (DESeq2 log2FC scale):

  1. Tipping point: the factor by which batch B would have to shrink fold changes for the regrowth
     projection to reach 0.5 (the "persistent" threshold).
  2. Positive control in batch B: FOLFIRI regrowth (vs Saline) reproduces the DTP signature in batch B.
     If batch B shrinks every fold change by a common factor k, FOLFIRI's true projection is k times its
     observed one; assuming no arm keeps more than the full signature (true projection <= 1), k <= 1/observed,
     which caps the batch-corrected CPT-11 regrowth projection.
  3. On-drug reference in batch B: CPT-11 resistant tumours (continuous drug, vs DMSO). Regrowth relative
     to this arm is unaffected by a common factor k, but the arm is a different biological state from DTP.
  4. Vehicle-vs-vehicle (DMSO vs Saline, batch B) as the noise floor.
  5. Cross-batch vehicle contrast (CTRL in batch A vs DMSO in batch B, both DMSO-treated), which estimates
     the batch shift directly. Needs the raw counts; skipped with a note if they are not downloaded.

Output: reports/statistical_results/GSE145356/batch_sensitivity.csv (+ batch_sensitivity.json)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from run_gse145356_persistence import LEDGER, OUT, PARAMS  # noqa: E402

from drug_memory_atlas.provenance import ProvenanceRecord, append_record  # noqa: E402

PERSISTENT_AT = PARAMS["persistent_at"]
ARMS = {
    "CPT_REGROW_vs_DMSO": "CPT-11 regrowth (primary withdrawal arm)",
    "FOLFIRI_REGROW_vs_SALINE": "FOLFIRI regrowth (batch-B positive control)",
    "CPT_RESIST_vs_DMSO": "CPT-11 resistant, continuous drug (batch-B on-drug reference)",
    "DMSO_vs_SALINE": "vehicle vs vehicle (batch-B noise floor)",
}


def responsive_signature(de_t: pd.DataFrame) -> pd.Series:
    """Treatment-responsive genes exactly as in the primary analysis (FDR, |LFC| and |z| thresholds)."""
    z = de_t.log2FoldChange / de_t.lfcSE
    keep = (
        (de_t.padj < PARAMS["treat_padj"])
        & (de_t.log2FoldChange.abs() >= PARAMS["min_abs_lfc_treat"])
        & (z.abs() >= PARAMS["min_z_treat"])
    )
    return de_t.log2FoldChange[keep]


def projection_stats(bt: pd.Series, bw: pd.Series) -> dict:
    """Projection of bw onto bt, cosine and norm ratio over genes present in both."""
    genes = bt.index.intersection(bw.dropna().index)
    a, b = bt[genes].to_numpy(), bw[genes].to_numpy()
    return {
        "projection": float(a @ b / (a @ a)),
        "cosine": float(a @ b / np.sqrt((a @ a) * (b @ b))),
        "norm_ratio": float(np.sqrt((b @ b) / (a @ a))),
        "n_genes": int(len(genes)),
    }


def attenuation_bounds(proj_primary: float, proj_positive_control: float) -> dict:
    """Tipping point and positive-control cap under a common multiplicative batch factor k."""
    tipping_k = PERSISTENT_AT / proj_primary if proj_primary > 0 else np.inf
    max_k = 1.0 / proj_positive_control if proj_positive_control > 0 else np.inf
    return {
        "tipping_point_k": float(tipping_k),
        "max_k_from_positive_control": float(max_k),
        "max_corrected_projection": float(min(1.0, proj_primary * max_k)),
        "tipping_point_reachable": bool(max_k >= tipping_k),
    }


def cross_batch_vehicle(bt: pd.Series) -> dict:
    """CTRL (batch A) vs DMSO (batch B): both vehicle, so the contrast is the batch shift."""
    from run_gse145356_persistence import load

    from drug_memory_atlas.analysis.differential_expression import run_deseq

    try:
        counts, meta = load()
    except (SystemExit, FileNotFoundError):
        return {"status": "skipped: raw counts not downloaded (run the GSE145356 download step)"}
    res = run_deseq(counts, meta, "condition", "CTRL", "DMSO", min_count=PARAMS["min_count"])
    res.to_csv(OUT / "de_CTRL_vs_DMSO_cross_batch.csv.gz", index_label="gene_id")
    stats = projection_stats(bt, res.log2FoldChange)
    depth = counts.sum(axis=1).groupby(meta.batch).median()
    return {
        "status": "done",
        "n_genes_padj_0.05": int((res.padj < 0.05).sum()),
        "n_genes_tested": int(len(res)),
        "batch_shift_projection_on_dtp_signature": stats["projection"],
        "batch_shift_cosine_with_dtp_signature": stats["cosine"],
        "batch_shift_norm_ratio": stats["norm_ratio"],
        "median_library_size_by_batch": {str(k): float(v) for k, v in depth.items()},
    }


def main() -> int:
    bt = responsive_signature(pd.read_csv(OUT / "de_CPT_DTP_vs_CTRL.csv.gz", index_col=0))
    rows = []
    for name, label in ARMS.items():
        bw = pd.read_csv(OUT / f"de_{name}.csv.gz", index_col=0).log2FoldChange
        rows.append({"arm": name, "description": label, **projection_stats(bt, bw)})
    df = pd.DataFrame(rows).set_index("arm")
    primary = df.loc["CPT_REGROW_vs_DMSO", "projection"]
    bounds = attenuation_bounds(primary, df.loc["FOLFIRI_REGROW_vs_SALINE", "projection"])
    bounds["regrowth_relative_to_resistant"] = float(primary / df.loc["CPT_RESIST_vs_DMSO", "projection"])
    bounds["cross_batch_vehicle"] = cross_batch_vehicle(bt)
    bounds["scale"] = "DESeq2 log2FC over the primary treatment-responsive genes"

    path = OUT / "batch_sensitivity.csv"
    df.reset_index().to_csv(path, index=False)
    jpath = OUT / "batch_sensitivity.json"
    jpath.write_text(json.dumps(bounds, indent=2) + "\n")
    for p in (path, jpath):
        append_record(
            ProvenanceRecord.for_file(
                p, inputs=[str(OUT)], step="gse145356_batch_sensitivity", source_ids=["GSE145356"]
            ),
            LEDGER,
        )
    with pd.option_context("display.width", 200, "display.precision", 3):
        print(df.drop(columns="description"))
    print(json.dumps(bounds, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
