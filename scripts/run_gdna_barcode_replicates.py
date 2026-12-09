"""Replicate-level clonal selection from gDNA barcode counts (WM989 A6-G3, Schaff et al. 2026).

Data: figshare 25024463 (processed), starcode-clustered barcode read counts. Fetched with
data.remote_zip (only these tables, not the 15 GB archive). Design per treatment (acid, cisplatin,
CoCl2, dabrafenib, doxorubicin, trametinib):
  DLS004: Split1 and Split2 = independently treated populations (biological replicates), each
          sequenced twice (Rep1/Rep2 = technical replicates);
  DLS005: one sample per treatment, from the experiment the scRNA-seq was made from; an
          independently barcoded population (see run_barcode_experiment_linkage.py).
There is no untreated gDNA sample in this deposit, so fold change from baseline is not available.

Questions:
  1. Is clonal selection reproducible across independently treated populations? Spearman correlation
     of log clone abundance between Split1 and Split2 of the same drug, compared with
     (a) technical replicates (measurement ceiling) and (b) different drugs from the same starting
     population (shared, drug-agnostic clone fitness).
  2. Does the clone-diversity ranking of drugs seen in the n = 1 scRNA-seq data hold in each
     independent split?

Outputs: reports/statistical_results/GSE279162_gDNA/
"""

from __future__ import annotations

import itertools
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from drug_memory_atlas.analysis.lineage import diversity
from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

SRC = RAW_DIR / "gse279162_gDNA_barcodes" / "repo" / "analyzed"
OUT = REPORTS_DIR / "statistical_results" / "GSE279162_gDNA"
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {"min_reads_union": 20, "top_n": 50, "rpm_pseudocount": 1.0}
DRUG_NAMES = {
    "Acid": "Acid",
    "Cis": "Cisplatin",
    "CoCl2": "CoCl2",
    "Dab": "Dabrafenib",
    "Dox": "Doxorubicin",
    "Tram": "Trametinib",
}
SCRNA_EFFECTIVE_CLONES = REPORTS_DIR / "statistical_results" / "GSE279162" / "clone_diversity.csv"


def load() -> pd.DataFrame:
    """Long table: sample, experiment, drug, split, rep, barcode, reads."""
    rows = []
    for f in sorted(SRC.glob("*/starcode/*_clusteredBarcodeReads_d8.txt")):
        name = f.parent.parent.name
        m = re.match(r"(DLS00[45])_(\w+?)_gDNA(?:_Split(\d)_Rep(\d))?$", name)
        if not m:
            raise ValueError(f"unexpected sample name {name}")
        exp, drug, split, rep = m.groups()
        t = pd.read_csv(f, sep="\t", header=None, names=["barcode", "reads"])
        t["sample"], t["experiment"], t["drug"] = name, exp, DRUG_NAMES[drug]
        t["split"], t["rep"] = (int(split) if split else 0), (int(rep) if rep else 0)
        rows.append(t)
    if not rows:
        raise SystemExit(f"no barcode tables under {SRC}; fetch them first (see docstring)")
    return pd.concat(rows, ignore_index=True)


def wide(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    w = df.pivot_table(index="barcode", columns=cols, values="reads", aggfunc="sum", fill_value=0)
    return w


def log_rpm(w: pd.DataFrame) -> pd.DataFrame:
    return np.log10(w.div(w.sum(0), axis=1) * 1e6 + PARAMS["rpm_pseudocount"])


def corr(w: pd.DataFrame, a, b) -> dict:
    """Spearman on log RPM over barcodes with >= min_reads_union reads in the pair; top-N overlap."""
    pair = w[[a, b]]
    keep = pair.sum(1) >= PARAMS["min_reads_union"]
    lr = log_rpm(pair[keep])
    rho = spearmanr(lr[a], lr[b])[0]
    top = PARAMS["top_n"]
    ta, tb = set(pair[a].nlargest(top).index), set(pair[b].nlargest(top).index)
    return {"spearman": float(rho), "n_barcodes": int(keep.sum()), f"top{top}_overlap": len(ta & tb) / top}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    df = load()
    d4 = df[df.experiment == "DLS004"]

    # 1a. technical replicates (same split, Rep1 vs Rep2)
    tech = wide(d4, ["drug", "split", "rep"])
    rows = []
    for drug, split in sorted({(d, s) for d, s, _ in tech.columns}):
        rows.append(
            {
                "comparison": "technical (Rep1 vs Rep2)",
                "drug_a": drug,
                "drug_b": drug,
                "split": split,
                **corr(tech, (drug, split, 1), (drug, split, 2)),
            }
        )
    # 1b. biological replicates (Split1 vs Split2, technical reps merged), and 1c. across drugs
    bio = wide(d4, ["drug", "split"])
    drugs = sorted({d for d, _ in bio.columns})
    for drug in drugs:
        rows.append(
            {
                "comparison": "biological (Split1 vs Split2, same drug)",
                "drug_a": drug,
                "drug_b": drug,
                "split": None,
                **corr(bio, (drug, 1), (drug, 2)),
            }
        )
    for da, db in itertools.combinations(drugs, 2):
        for sa, sb in [(1, 1), (2, 2), (1, 2), (2, 1)]:
            rows.append(
                {
                    "comparison": "different drugs (same starting population)",
                    "drug_a": da,
                    "drug_b": db,
                    "split": f"{sa}v{sb}",
                    **corr(bio, (da, sa), (db, sb)),
                }
            )
    rep = pd.DataFrame(rows)
    rep.to_csv(OUT / "replicate_concordance.csv", index=False)
    summ = rep.groupby("comparison")[["spearman", f"top{PARAMS['top_n']}_overlap"]].agg(["median", "min", "max"])
    summ.round(3).to_csv(OUT / "replicate_concordance_summary.csv")

    # 2. diversity per independent split vs the scRNA-seq estimate
    div = []
    for (drug, split), col in bio.items():
        nz = col[col > 0]
        div.append({"drug": drug, "split": split, "reads": int(nz.sum()), **diversity(nz / nz.sum())})
    for drug, sub in df[df.experiment == "DLS005"].groupby("drug"):
        c = sub.groupby("barcode").reads.sum()
        div.append({"drug": drug, "split": "DLS005", "reads": int(c.sum()), **diversity(c / c.sum())})
    div = pd.DataFrame(div)
    if SCRNA_EFFECTIVE_CLONES.exists():
        sc = pd.read_csv(SCRNA_EFFECTIVE_CLONES).set_index("sample_id").effective_clones
        div["scRNA_effective_clones"] = div.drug.map(sc)
    div.to_csv(OUT / "diversity_by_replicate.csv", index=False)
    ranks = div.pivot_table(index="drug", columns="split", values="effective_clones").rank()
    if "scRNA_effective_clones" in div:
        ranks["scRNA"] = div.drop_duplicates("drug").set_index("drug").scRNA_effective_clones.rank()
    rank_rho = ranks.corr(method="spearman")
    rank_rho.round(3).to_csv(OUT / "diversity_rank_agreement.csv")

    (OUT / "run_parameters.json").write_text(
        json.dumps({"parameters": PARAMS, "source": "figshare:25024463"}, indent=2)
    )
    for p in OUT.iterdir():
        if p.suffix in {".csv", ".json"}:
            append_record(
                ProvenanceRecord.for_file(
                    p,
                    inputs=[str(SRC)],
                    step="gdna_barcode_replicates",
                    parameters=PARAMS,
                    source_ids=["figshare:25024463"],
                ),
                LEDGER,
            )
    with pd.option_context("display.width", 200):
        print(summ.round(3))
        print(
            rep[rep.comparison.str.startswith("biological")][
                ["drug_a", "spearman", "n_barcodes", f"top{PARAMS['top_n']}_overlap"]
            ].round(3)
        )
        print(
            div.pivot_table(index="drug", columns="split", values="effective_clones")
            .round(1)
            .join(div.drop_duplicates("drug").set_index("drug").get("scRNA_effective_clones"))
        )
        print(rank_rho.round(2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
