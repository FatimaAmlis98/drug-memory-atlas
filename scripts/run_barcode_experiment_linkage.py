"""Which barcode experiment is the scRNA-seq, and are the gDNA experiments the same barcoded population?

Data:
  - Science Data Bank 10.57760/sciencedb.14653 (barcode pipeline output, experiment DLS005):
    per-sample read counts over one shared barcode list, for the nine 10x cDNA libraries
    (the GSE279162 scRNA-seq samples) and six gDNA samples. Barcodes are written as a 16 bp
    constant prefix (GCTGTACAAGTAGGAT) + 70 bp.
  - figshare 25024463 (gDNA, experiments DLS004 and DLS005), starcode d8 centroids, 100 bp,
    reverse complement. The last 70 bp equal the reverse complement of the Science Data Bank 70 bp.

Questions:
  1. Do the 10x cDNA and gDNA libraries of DLS005 agree (top barcodes and their shares)? If so, the
     scRNA-seq arm is the DLS005 experiment and its gDNA is a same-population, independent assay.
  2. Do DLS004 and DLS005 share barcodes? Same-experiment pairs serve as the positive control.
  3. Barcode groups: barcodes that dominate one drug and are near zero elsewhere, and that move
     together across samples, are candidate multi-integration clones (checked at the cell level in
     run_cell_barcode_linkage.py).

Outputs: reports/statistical_results/GSE279162_gDNA/
"""

from __future__ import annotations

import json
import re
import sys

import pandas as pd

from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

SCIDB = RAW_DIR / "gse279162_scidb_barcodes"
FIG = RAW_DIR / "gse279162_gDNA_barcodes" / "repo" / "analyzed"
OUT = REPORTS_DIR / "statistical_results" / "GSE279162_gDNA"
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PREFIX = "GCTGTACAAGTAGGAT"
PARAMS = {"min_reads_shared": 20, "top_n": 5, "key_bp": 70}
DRUGS = ["Acid", "Cis", "CoCl2", "Dab", "Dox", "Tram"]
_RC = str.maketrans("ACGTN", "TGCAN")


def rc(s: str) -> str:
    return s.translate(_RC)[::-1]


def load_scidb() -> pd.DataFrame:
    """Barcodes (70 bp, figshare orientation) x samples, read counts."""
    cols, index = {}, None
    for f in sorted(SCIDB.glob("sc_output_counts_DLS005_*_S*.txt")):
        name = re.search(r"DLS005_(.+)_S\d+\.txt$", f.name).group(1)
        t = pd.read_csv(f, sep="\t", header=None, names=["bc", "n"])
        if not t.bc.str.startswith(PREFIX).all():
            raise ValueError(f"unexpected barcode prefix in {f.name}")
        if index is None:
            index = t.bc
        elif not t.bc.equals(index):
            raise ValueError("Science Data Bank tables do not share one barcode list")
        cols[name] = t.n.to_numpy()
    if not cols:
        raise SystemExit(f"no Science Data Bank tables under {SCIDB}")
    m = pd.DataFrame(cols, index=[rc(s[len(PREFIX) :]) for s in index])
    return m.groupby(level=0).sum()


def load_figshare() -> pd.DataFrame:
    cols = {}
    for d in sorted(FIG.iterdir()):
        g = pd.read_csv(next(d.glob("starcode/*_d8.txt")), sep="\t", header=None, names=["bc", "n"])
        cols[d.name] = g.groupby(g.bc.str[-PARAMS["key_bp"] :]).n.sum()
    return pd.DataFrame(cols).fillna(0).astype(int)


def shared(a: pd.Series, b: pd.Series) -> dict:
    a, b = a[a >= PARAMS["min_reads_shared"]], b[b >= PARAMS["min_reads_shared"]]
    inter = a.index.intersection(b.index)
    return {"reads_in_shared_barcodes": a[inter].sum() / a.sum(), "barcodes_shared": len(inter) / len(a)}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    sc, fg = load_scidb(), load_figshare()
    scf, fgf = sc / sc.sum(), fg / fg.sum()

    # 1. DLS005: 10x cDNA vs gDNA (both deposits) for each drug's top barcodes
    rows = []
    for drug in DRUGS:
        top = scf[f"{drug}_10xcDNA"].nlargest(PARAMS["top_n"])
        for rank, (bc, share) in enumerate(top.items(), 1):
            rows.append(
                {
                    "drug": drug,
                    "rank_in_10x": rank,
                    "barcode_70bp": bc,
                    "share_10x_cDNA": share,
                    "share_gDNA_DLS005_scidb": scf.at[bc, f"{drug}_gDNA"],
                    "share_gDNA_DLS005_figshare": fgf[f"DLS005_{drug}_gDNA"].get(bc, 0.0),
                    "max_share_DLS004_any_split": fgf.filter(like=f"DLS004_{drug}_")
                    .reindex([bc])
                    .fillna(0)
                    .max(1)
                    .iloc[0],
                    "max_share_other_drugs_10x": scf.loc[bc, [f"{d}_10xcDNA" for d in DRUGS if d != drug]].max(),
                    "max_share_naive_10x": scf.filter(like="Naive").loc[bc].max(),
                }
            )
    top = pd.DataFrame(rows)
    top.to_csv(OUT / "dls005_top_barcodes_10x_vs_gDNA.csv", index=False)

    # 2. barcode sharing within and between experiments (figshare gDNA, technical Rep1 for DLS004)
    pairs = [("DLS004_Cis_gDNA_Split1_Rep1", "DLS004_Cis_gDNA_Split2_Rep1", "same experiment, same drug")]
    pairs += [
        (f"DLS004_{a}_gDNA_Split1_Rep1", f"DLS004_{b}_gDNA_Split1_Rep1", "same experiment, different drug")
        for a, b in [("Cis", "CoCl2"), ("Dab", "Tram")]
    ]
    pairs += [
        (f"DLS005_{a}_gDNA", f"DLS005_{b}_gDNA", "same experiment, different drug")
        for a, b in [("Cis", "CoCl2"), ("Dab", "Tram")]
    ]
    pairs += [(f"DLS004_{d}_gDNA_Split1_Rep1", f"DLS005_{d}_gDNA", "different experiment, same drug") for d in DRUGS]
    ov = pd.DataFrame([{"sample_a": a, "sample_b": b, "relation": r, **shared(fg[a], fg[b])} for a, b, r in pairs])
    ov.to_csv(OUT / "experiment_barcode_sharing.csv", index=False)
    in_fig = sc.index.isin(fg.index)
    summary = {
        "scidb_barcodes": int(len(sc)),
        "scidb_barcodes_found_in_figshare": float(in_fig.mean()),
        # the same DLS005 gDNA libraries in both deposits: share of reads whose barcode is found in figshare
        "dls005_gDNA_reads_matched_in_figshare": {
            d: float(
                sc.loc[sc.index.isin(fg.index[fg[f"DLS005_{d}_gDNA"] > 0]), f"{d}_gDNA"].sum() / sc[f"{d}_gDNA"].sum()
            )
            for d in DRUGS
        },
    }
    (OUT / "linkage_parameters.json").write_text(
        json.dumps(
            {
                "parameters": PARAMS,
                "sources": ["sciencedb:10.57760/sciencedb.14653", "figshare:25024463"],
                "summary": summary,
            },
            indent=2,
        )
    )
    for name in ["dls005_top_barcodes_10x_vs_gDNA.csv", "experiment_barcode_sharing.csv", "linkage_parameters.json"]:
        append_record(
            ProvenanceRecord.for_file(
                OUT / name,
                inputs=[str(SCIDB), str(FIG)],
                step="barcode_experiment_linkage",
                parameters=PARAMS,
                source_ids=["sciencedb:10.57760/sciencedb.14653", "figshare:25024463"],
            ),
            LEDGER,
        )
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(top[top.rank_in_10x <= 3].round(3).to_string(index=False))
        print(ov.round(3).to_string(index=False))
        print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
