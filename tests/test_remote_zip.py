import os
import zipfile

from test_download_provenance import server  # noqa: F401  (pytest fixture: local HTTP server with Range support)

from drug_memory_atlas.data.remote_zip import HTTPRangeFile, extract_remote_members, list_remote_zip


def test_list_and_extract_one_member_without_full_download(server, tmp_path):  # noqa: F811
    root, base = server
    big = os.urandom(3_000_000)  # incompressible filler member
    with zipfile.ZipFile(root / "a.zip", "w", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("data/big.bin", big)
        z.writestr("data/table.txt", "barcode\treads\nACGT\t10\n")
    url = f"{base}/a.zip"
    names = [i.filename for i in list_remote_zip(url)]
    assert names == ["data/big.bin", "data/table.txt"]
    f = HTTPRangeFile(url, block_size=64 * 1024)
    with zipfile.ZipFile(f) as z:
        assert z.read("data/table.txt") == b"barcode\treads\nACGT\t10\n"
    assert f.bytes_fetched < 0.1 * (root / "a.zip").stat().st_size  # only index + one member fetched
    out = extract_remote_members(url, ["data/table.txt"], tmp_path / "x")
    assert out[0].read_text().startswith("barcode")


def test_seek_and_read_matches_file(server):  # noqa: F811
    root, base = server
    payload = bytes(range(256)) * 1000
    (root / "p.bin").write_bytes(payload)
    f = HTTPRangeFile(f"{base}/p.bin", block_size=1000)
    f.seek(12345)
    assert f.read(5000) == payload[12345:17345]
    f.seek(-10, 2)
    assert f.read() == payload[-10:]
