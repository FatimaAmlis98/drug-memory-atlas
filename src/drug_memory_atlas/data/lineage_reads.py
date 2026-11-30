"""Count lineage barcodes per cell from paired 10x barcode-amplicon reads.

Read layout (10x 3' v3 with a lineage-barcode amplicon): R1 = 16 bp cell barcode + 12 bp UMI;
R2 contains a constant prefix followed by the lineage barcode.
"""

from __future__ import annotations

import collections
from collections.abc import Iterable, Iterator

import pandas as pd

_RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(_RC)[::-1]


def _records(lines: Iterable[str]) -> Iterator[tuple[str, str]]:
    it = iter(lines)
    for header in it:
        seq = next(it)
        next(it)
        next(it)
        yield header.split()[0], seq


def count_cell_barcodes(
    r1: Iterable[str],
    r2: Iterable[str],
    whitelist: set[str],
    prefix: str,
    bc_len: int = 70,
    cb_len: int = 16,
    umi_len: int = 12,
) -> tuple[pd.DataFrame, dict]:
    """UMI counts per (cell barcode, lineage barcode), keeping exact whitelist matches only.

    Returns the table (columns cb, bc, umi) and read statistics. Raises if R1 and R2 go out of sync.
    """
    umis: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    n = hit = 0
    for (h1, s1), (h2, s2) in zip(_records(r1), _records(r2), strict=True):
        n += 1
        if h1 != h2:
            raise ValueError(f"R1/R2 out of sync at read {n}: {h1} vs {h2}")
        i = s2.find(prefix)
        if i < 0:
            continue
        bc = s2[i + len(prefix) : i + len(prefix) + bc_len]
        if bc in whitelist:
            hit += 1
            umis[(s1[:cb_len], bc)].add(s1[cb_len : cb_len + umi_len])
    table = pd.DataFrame([(cb, bc, len(u)) for (cb, bc), u in umis.items()], columns=["cb", "bc", "umi"])
    return table, {"reads": n, "whitelisted_reads": hit}
