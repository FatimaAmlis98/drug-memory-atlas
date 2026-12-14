"""Is the GSE145356 vehicle batch shift explained by sequencing depth? (decision D19)

The cross-batch vehicle contrast (CTRL in batch A vs DMSO in batch B, both DMSO-treated) lies along the
CPT-11 DTP signature (run_gse145356_batch_sensitivity.py). Batch A is sequenced about twice as deep as
batch B. This script binomially thins every batch-A sample to the batch-B median library size (3 seeds),
re-fits CPT_DTP vs CTRL, CTRL vs DMSO and CPT_REGROW vs CTRL, and projects the last two onto the DTP
signature, both re-derived from the thinned data and from the full-depth data.

Output: reports/statistical_results/GSE145356/depth_matched_batch_check.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from run_gse145356_batch_sensitivity import projection_stats, responsive_signature  # noqa: E402
from run_gse145356_persistence import LEDGER, OUT, PARAMS, load  # noqa: E402

from drug_memory_atlas.analysis.differential_expression import run_deseq  # noqa: E402
from drug_memory_atlas.provenance import ProvenanceRecord, append_record  # noqa: E402

SEEDS = (1, 2, 3)


def thin_to_depth(counts: pd.DataFrame, samples, target: float, rng: np.random.Generator) -> pd.DataFrame:
    """Binomially thin ``samples`` (rows of a samples x genes count table) to about ``target`` total reads."""
    out = counts.copy()
    lib = counts.sum(axis=1)
    for s in samples:
        p = min(1.0, target / lib[s])
        out.loc[s] = rng.binomial(counts.loc[s].to_numpy().astype(np.int64), p)
    return out


def contrasts(counts: pd.DataFrame, meta: pd.DataFrame, bt_full: pd.Series, tag: str) -> dict:
    mc = PARAMS["min_count"]
    bt_new = responsive_signature(run_deseq(counts, meta, "condition", "CPT_DTP", "CTRL", min_count=mc))
    veh = run_deseq(counts, meta, "condition", "CTRL", "DMSO", min_count=mc)
    reg = run_deseq(counts, meta, "condition", "CPT_REGROW", "CTRL", min_count=mc)
    out = {
        "tag": tag,
        "n_sig_dtp_genes": int(len(bt_new)),
        "veh_n_padj05": int((veh.padj < 0.05).sum()),
        "veh_n_tested": int(len(veh)),
    }
    for name, bt in (("sig_rederived", bt_new), ("sig_fulldepth", bt_full)):
        v = projection_stats(bt, veh.log2FoldChange)
        r = projection_stats(bt, reg.log2FoldChange)
        out[f"veh_proj_{name}"] = v["projection"]
        out[f"veh_cos_{name}"] = v["cosine"]
        out[f"veh_norm_{name}"] = v["norm_ratio"]
        out[f"regrow_vs_ctrl_proj_{name}"] = r["projection"]
        out[f"regrow_vs_ctrl_cos_{name}"] = r["cosine"]
    return out


def main() -> int:
    counts, meta = load()
    lib = counts.sum(axis=1)
    target = float(lib[meta.batch == "B"].median())
    batch_a = meta.index[meta.batch == "A"]
    bt_full = responsive_signature(
        run_deseq(counts, meta, "condition", "CPT_DTP", "CTRL", min_count=PARAMS["min_count"])
    )
    rows = [contrasts(counts, meta, bt_full, "full_depth")]
    for seed in SEEDS:
        thinned = thin_to_depth(counts, batch_a, target, np.random.default_rng(seed))
        rows.append(contrasts(thinned, meta, bt_full, f"downsampled_seed{seed}"))
    df = pd.DataFrame(rows)
    path = OUT / "depth_matched_batch_check.csv"
    df.to_csv(path, index=False)
    append_record(
        ProvenanceRecord.for_file(
            path, inputs=[str(OUT)], step="gse145356_depth_matched_batch", source_ids=["GSE145356"]
        ),
        LEDGER,
    )
    with pd.option_context("display.width", 250, "display.precision", 3):
        print(df.set_index("tag").T)
    return 0


if __name__ == "__main__":
    sys.exit(main())
