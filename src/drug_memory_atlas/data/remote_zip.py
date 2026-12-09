"""Read members of a large remote .zip without downloading the whole archive.

A zip file keeps its central directory (the index) at the end, and every member can be located
from it. With HTTP Range requests, ``zipfile`` can therefore list the archive and extract chosen
members, fetching only those bytes. Used for multi-GB figshare deposits of which only a few small
tables are needed.
"""

from __future__ import annotations

import io
import urllib.request
import zipfile
from pathlib import Path

USER_AGENT = "drug-memory-atlas/0.1 (research data download)"


class HTTPRangeFile(io.RawIOBase):
    """Seekable, read-only file object backed by HTTP Range requests.

    Small reads are served from a block cache, because ``zipfile`` issues many tiny reads.
    """

    def __init__(self, url: str, block_size: int = 1 << 20, timeout: int = 120):
        self.url, self.block_size, self.timeout = url, block_size, timeout
        req = urllib.request.Request(url, headers={"Range": "bytes=0-0", "User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            if r.status != 206:
                raise OSError(f"server does not support range requests (HTTP {r.status})")
            total = r.headers.get("Content-Range", "").rsplit("/", 1)[-1]
        if not total.isdigit():
            raise OSError("server did not report the file size")
        self.size = int(total)
        self.pos = 0
        self._cache: dict[int, bytes] = {}
        self.bytes_fetched = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        base = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence]
        self.pos = max(0, base + offset)
        return self.pos

    def _fetch(self, start: int, end: int) -> bytes:
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{end}", "User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=self.timeout) as r:
            data = r.read()
        if len(data) != end - start + 1:
            raise OSError(f"short read for bytes {start}-{end}")
        self.bytes_fetched += len(data)
        return data

    def read(self, n: int = -1) -> bytes:
        if self.pos >= self.size:
            return b""
        end = self.size if n < 0 else min(self.size, self.pos + n)
        if end - self.pos > 4 * self.block_size:  # large read: fetch directly, bypass cache
            data = self._fetch(self.pos, end - 1)
        else:
            parts = []
            p = self.pos
            while p < end:
                b = p // self.block_size
                if b not in self._cache:
                    lo = b * self.block_size
                    self._cache[b] = self._fetch(lo, min(self.size, lo + self.block_size) - 1)
                blk = self._cache[b]
                off = p - b * self.block_size
                take = min(len(blk) - off, end - p)
                parts.append(blk[off : off + take])
                p += take
            data = b"".join(parts)
        self.pos += len(data)
        return data

    def readinto(self, buf) -> int:
        data = self.read(len(buf))
        buf[: len(data)] = data
        return len(data)


def list_remote_zip(url: str) -> list[zipfile.ZipInfo]:
    """Return the member list of a remote zip archive (reads only its index)."""
    with zipfile.ZipFile(HTTPRangeFile(url)) as z:
        return z.infolist()


def extract_remote_members(url: str, members: list[str], dest: Path) -> list[Path]:
    """Extract the named members of a remote zip into ``dest`` (paths sanitised by zipfile)."""
    dest.mkdir(parents=True, exist_ok=True)
    out = []
    with zipfile.ZipFile(HTTPRangeFile(url)) as z:
        for m in members:
            out.append(Path(z.extract(m, path=dest)))
    return out
