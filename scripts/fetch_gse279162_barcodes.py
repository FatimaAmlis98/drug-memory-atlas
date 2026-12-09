"""Fetch the GSE279162 lineage-barcode count tables (no raw reads).

1. figshare 25024463: the starcode d8 tables for the DLS004 and DLS005 gDNA samples, extracted from
   the 15 GB archive with HTTP Range requests (data.remote_zip), about 62 MB.
2. Science Data Bank 10.57760/sciencedb.14653: per-sample count tables for the nine 10x cDNA
   libraries and six DLS005 gDNA samples, about 424 MB.

Each file is size-checked and recorded in the provenance ledger. Files already present and verified
are not fetched again.

Usage: python scripts/fetch_gse279162_barcodes.py
"""

from __future__ import annotations

import json
import re
import sys
import urllib.request

from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR
from drug_memory_atlas.data.download import download
from drug_memory_atlas.data.remote_zip import extract_remote_members, list_remote_zip
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

LEDGER = PROCESSED_DIR / "provenance.jsonl"
FIGSHARE_ZIP = "https://ndownloader.figshare.com/files/44137190"
FIGSHARE_DEST = RAW_DIR / "gse279162_gDNA_barcodes"
FIGSHARE_MEMBER = re.compile(r"repo/analyzed/DLS00[45]_\w+_gDNA[\w]*/starcode/\w+_clusteredBarcodeReads_d8\.txt$")
SCIDB_DATASET = "f2c407eb18c04ef69ec023746c1dc097"  # 10.57760/sciencedb.14653
SCIDB_TREE = "https://www.scidb.cn/api/gin-sdb-filetree/public/file/childrenFileListByPath"
SCIDB_DOWNLOAD = "https://china.scidb.cn/download?fileId={}"
SCIDB_DEST = RAW_DIR / "gse279162_scidb_barcodes"


def scidb_list(dataset: str, path: str = "/V1") -> list[dict]:
    """All files below ``path`` (recursive), via the public file-tree API used by the website."""
    out, index = [], 0
    while True:
        body = json.dumps({"dataSetId": dataset, "version": "V1", "path": path, "lastIndex": index, "pageSize": 100})
        req = urllib.request.Request(SCIDB_TREE, body.encode(), {"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=60) as r:
            page = json.load(r)["data"] or []
        for f in page:
            out += scidb_list(dataset, f["path"]) if f["dir"] else [f]
        if len(page) < 100:
            return out
        index = page[-1]["index"] + 1


def fetch_figshare() -> None:
    members = [z.filename for z in list_remote_zip(FIGSHARE_ZIP) if FIGSHARE_MEMBER.search(z.filename)]
    todo = [m for m in members if not (FIGSHARE_DEST / m).exists()]
    print(f"figshare: {len(members)} tables, {len(todo)} to fetch")
    for path in extract_remote_members(FIGSHARE_ZIP, todo, FIGSHARE_DEST):
        rel = path.relative_to(FIGSHARE_DEST).as_posix()
        append_record(
            ProvenanceRecord.for_file(
                path,
                inputs=[f"{FIGSHARE_ZIP}#{rel}"],
                step="fetch_gse279162_barcodes",
                source_ids=["figshare:25024463"],
            ),
            LEDGER,
        )


def fetch_scidb() -> None:
    files = [f for f in scidb_list(SCIDB_DATASET) if f["fileName"].startswith("sc_output_counts_")]
    print(f"Science Data Bank: {len(files)} count tables")
    for f in files:
        res = download(
            SCIDB_DOWNLOAD.format(f["id"]),
            SCIDB_DEST,
            filename=f["fileName"],
            ledger=LEDGER,
            source_id="sciencedb:10.57760/sciencedb.14653",
            expected_size=f["size"],  # the server does not answer HEAD; size comes from the file listing
        )
        print(f"  {res.path.name}: {'downloaded' if res.downloaded else 'verified, reused'}")


def main() -> int:
    fetch_figshare()
    fetch_scidb()
    return 0


if __name__ == "__main__":
    sys.exit(main())
