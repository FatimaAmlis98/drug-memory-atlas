import pytest

from drug_memory_atlas.data.lineage_reads import count_cell_barcodes, revcomp

PREFIX = "GCTGTACAAGTAGGAT"
BC_A, BC_B = "A" * 10, "C" * 10


def fastq(records):
    for name, seq in records:
        yield from (f"@{name} 1:N:0", seq, "+", "E" * len(seq))


def test_revcomp():
    assert revcomp("AACGTN") == "NACGTT"


def test_counts_umis_per_cell_and_barcode():
    cell1, cell2 = "AAAACCCCGGGGTTTT", "TTTTGGGGCCCCAAAA"
    r1 = [
        ("r1", cell1 + "U" * 12),
        ("r2", cell1 + "U" * 12),  # duplicate UMI: counted once
        ("r3", cell1 + "V" * 12),
        ("r4", cell2 + "U" * 12),
        ("r5", cell2 + "W" * 12),
        ("r6", cell2 + "X" * 12),
    ]
    r2 = [
        ("r1", "NNN" + PREFIX + BC_A + "TT"),
        ("r2", "NNN" + PREFIX + BC_A + "TT"),
        ("r3", "NNN" + PREFIX + BC_A + "TT"),
        ("r4", "N" + PREFIX + BC_B),
        ("r5", "NNNNNNN" + BC_B),  # no prefix: ignored
        ("r6", "N" + PREFIX + "G" * 10),  # not whitelisted: ignored
    ]
    table, stats = count_cell_barcodes(fastq(r1), fastq(r2), {BC_A, BC_B}, PREFIX, bc_len=10)
    got = {(r.cb, r.bc): r.umi for r in table.itertuples()}
    assert got == {(cell1, BC_A): 2, (cell2, BC_B): 1}
    assert stats == {"reads": 6, "whitelisted_reads": 4}


def test_out_of_sync_reads_raise():
    r1 = fastq([("a", "A" * 28)])
    r2 = fastq([("b", PREFIX + BC_A)])
    with pytest.raises(ValueError, match="out of sync"):
        count_cell_barcodes(r1, r2, {BC_A}, PREFIX, bc_len=10)


def test_unequal_read_counts_raise():
    r1 = fastq([("a", "A" * 28), ("b", "A" * 28)])
    r2 = fastq([("a", PREFIX + BC_A)])
    with pytest.raises(ValueError):
        count_cell_barcodes(r1, r2, {BC_A}, PREFIX, bc_len=10)
