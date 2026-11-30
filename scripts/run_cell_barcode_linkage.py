"""Link GSE279162 scRNA-seq clone IDs to lineage-barcode sequences, at the single-cell level.

The GEO matrices name lineage features L1, L2, ... without sequences. The raw 10x barcode-amplicon
reads (Science Data Bank 10.57760/sciencedb.14654, experiment DLS005) carry both the 10x cell barcode
(R1: 16 bp cell barcode + 12 bp UMI) and the lineage barcode (R2: GCTGTACAAGTAGGAT + 70 bp). Streaming
one sequencing lane gives UMI counts per (cell, sequence); joining on the cell barcode links each GEO
clone ID to a sequence, and shows whether the dominant barcodes are separate clones or one clone with
several integrations.

Only barcodes with >= 5 reads in the sample's Science Data Bank count table are kept (exact match),
which covers > 99% of reads. The streamed table is cached under data/processed/ and reused.

Usage: python scripts/run_cell_barcode_linkage.py [Cisplatin]
Outputs: reports/statistical_results/GSE279162_gDNA/cell_linkage_<sample>_*.csv
"""

from __future__ import annotations

import http.client
import json
import sys
import time
import urllib.error
import urllib.request

import pandas as pd

from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.data.lineage_reads import count_cell_barcodes, revcomp
from drug_memory_atlas.data.loaders import assign_clones, load_10x_with_lineage
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

DOWNLOAD = "https://china.scidb.cn/download?fileId={}"
PREFIX = "GCTGTACAAGTAGGAT"
OUT = REPORTS_DIR / "statistical_results" / "GSE279162_gDNA"
CACHE = PROCESSED_DIR / "GSE279162_cell_barcodes"
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {"whitelist_min_reads": 5, "min_umi_per_cell_barcode": 2, "top_n": 3, "lane": "L001"}
# sample -> (GEO prefix, Science Data Bank count-table tag, R1 file id, R2 file id) for lane L001
SAMPLES = {
    "Cisplatin": (
        "GSM8563006_Cisplatin_filtered_",
        "Cis_10xcDNA",
        "9b840bbcdc71557397419b5d61811e39",
        "1a553c21a122e56c793ce25e95b7ec11",
    ),
}


def _lines(url: str, retries: int = 8):
    """Lines of a remote text file. A dropped or early-closed connection resumes from the last
    complete line with an HTTP Range request; the total size is checked at the end."""
    offset, attempt, total = 0, 0, None
    while total is None or offset < total:
        headers = {"Range": f"bytes={offset}-"}
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=600) as r:
                if r.status != 206:
                    raise RuntimeError("server ignored the Range request; cannot resume")
                total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                for ln in r:
                    if not ln.endswith(b"\n") and offset + len(ln) < total:
                        break  # connection closed mid-line: resume from this line's start
                    offset += len(ln)
                    yield ln.rstrip(b"\n").decode()
        except (ConnectionError, TimeoutError, urllib.error.URLError, http.client.IncompleteRead) as e:
            print(f"connection lost at byte {offset} ({e})")
        if total is not None and offset >= total:
            return
        attempt += 1
        if attempt > retries:
            raise RuntimeError(f"gave up after {retries} resumes at byte {offset} of {total}")
        print(f"resuming at byte {offset} (attempt {attempt}/{retries})")
        time.sleep(min(60, 2**attempt))


def main(argv: list[str]) -> int:
    sample = argv[0] if argv else "Cisplatin"
    geo_prefix, tag, r1, r2 = SAMPLES[sample]
    OUT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(
        next((RAW_DIR / "gse279162_scidb_barcodes").glob(f"sc_output_counts_DLS005_{tag}_S*.txt")),
        sep="\t",
        header=None,
        names=["bc", "n"],
    )
    counts = counts[counts.n >= PARAMS["whitelist_min_reads"]]
    cache = CACHE / f"{sample}_{PARAMS['lane']}_cell_barcode_umis.tsv.gz"
    if cache.exists():
        cb = pd.read_csv(cache, sep="\t")
    else:
        whitelist = set(counts.bc.str[len(PREFIX) :])
        cb, stats = count_cell_barcodes(_lines(DOWNLOAD.format(r1)), _lines(DOWNLOAD.format(r2)), whitelist, PREFIX)
        print(f"reads {stats['reads']}, whitelisted lineage reads {stats['whitelisted_reads']}")
        cb.to_csv(cache, sep="\t", index=False)
    cb["bc"] = cb.bc.map(revcomp)  # figshare orientation, as in the other GSE279162_gDNA tables

    adata, lin = load_10x_with_lineage(RAW_DIR / "GSE279162" / geo_prefix, sample)
    cl = assign_clones(lin, list(adata.uns["lineage_features"]))
    cl["cb"] = [c.split("_", 1)[1].split("-")[0] for c in adata.obs_names]
    found = float(cl.cb.isin(cb.cb).mean())
    cb = cb[cb.cb.isin(cl.cb) & (cb.umi >= PARAMS["min_umi_per_cell_barcode"])]

    # each GEO clone ID -> the sequence most often detected in its cells
    m = cl.query("clone_status == 'assigned'").merge(cb, on="cb")
    link = m.groupby(["clone_id", "bc"]).size().rename("cells").reset_index().sort_values("cells", ascending=False)
    per_clone = link.groupby("clone_id").cells.sum()
    best = link.drop_duplicates("clone_id").set_index("clone_id")
    best["purity"] = best.cells / per_clone.reindex(best.index)
    best["share_of_all_cells"] = cl.query("clone_status == 'assigned'").clone_id.value_counts().reindex(
        best.index
    ) / len(cl)
    best = best.sort_values("share_of_all_cells", ascending=False)
    best.head(50).rename(columns={"bc": "barcode_70bp", "cells": "cells_with_barcode"}).to_csv(
        OUT / f"cell_linkage_{sample}_clone_to_barcode.csv"
    )

    # do the top barcodes occur in the same cells (one multi-integration clone) or in different cells?
    top = best.bc.head(PARAMS["top_n"]).tolist()
    wide = cb[cb.bc.isin(top)].pivot_table(index="cb", columns="bc", values="umi", fill_value=0) > 0
    wide = wide.reindex(columns=top, fill_value=False)
    co = wide.value_counts().rename("cells").reset_index()
    co.columns = [f"barcode_{i + 1}" for i in range(len(top))] + ["cells"]
    co.to_csv(OUT / f"cell_linkage_{sample}_top_barcode_cooccurrence.csv", index=False)

    summary = {
        "sample": sample,
        "geo_cells": len(cl),
        "geo_cells_found_in_lane": found,
        "top_clones": best.head(PARAMS["top_n"])[["bc", "purity", "share_of_all_cells"]]
        .reset_index()
        .to_dict("records"),
    }
    (OUT / f"cell_linkage_{sample}_summary.json").write_text(json.dumps({"parameters": PARAMS, **summary}, indent=2))
    for p in OUT.glob(f"cell_linkage_{sample}_*"):
        append_record(
            ProvenanceRecord.for_file(
                p,
                inputs=[str(cache), str(RAW_DIR / "GSE279162" / geo_prefix)],
                step="cell_barcode_linkage",
                parameters=PARAMS,
                source_ids=["sciencedb:10.57760/sciencedb.14654", "GEO:GSE279162"],
            ),
            LEDGER,
        )
    print(json.dumps(summary, indent=1))
    print(co.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
