"""Opening inputs and outputs: plain files, gzip and standard streams."""

from __future__ import annotations

import gzip
import io
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from typing import TextIO

STDIO = "-"
_GZIP_MAGIC = b"\x1f\x8b"


def is_gzip(path: str) -> bool:
    with open(path, "rb") as handle:
        return handle.read(2) == _GZIP_MAGIC


class _PrefixedReader(io.RawIOBase):
    """Replays an already-read prefix before delegating to ``stream``."""

    def __init__(self, prefix: bytes, stream):
        self._prefix = prefix
        self._stream = stream

    def readable(self) -> bool:
        return True

    def readinto(self, buf) -> int:
        if self._prefix:
            n = min(len(self._prefix), len(buf))
            buf[:n] = self._prefix[:n]
            self._prefix = self._prefix[n:]
            return n
        read = getattr(self._stream, "read1", self._stream.read)
        data = read(len(buf))
        if not data:
            return 0
        buf[: len(data)] = data
        return len(data)


def _read_magic(stream) -> bytes:
    chunks = []
    remaining = len(_GZIP_MAGIC)
    while remaining:
        chunk = stream.read(remaining)
        if not chunk:
            break
        chunks.append(chunk)
        remaining -= len(chunk)
    return b"".join(chunks)


@contextmanager
def open_input(path: str) -> Iterator[TextIO]:
    """Read text from a file, or from standard input for ``-``.

    Gzip (including bgzip) is recognised by content, not by file name.
    """
    raw = sys.stdin.buffer if path == STDIO else open(path, "rb")
    prefixed: io.BufferedReader | None = None
    packed: gzip.GzipFile | None = None
    text: io.TextIOWrapper | None = None
    try:
        if raw.seekable():
            pos = raw.tell()
            head = _read_magic(raw)
            raw.seek(pos)
            stream = raw
        else:
            head = _read_magic(raw)
            prefixed = io.BufferedReader(_PrefixedReader(head, raw))
            stream = prefixed
        if head == _GZIP_MAGIC:
            packed = gzip.GzipFile(fileobj=stream)
            data = packed
        else:
            data = stream
        text = io.TextIOWrapper(data, encoding="utf-8")
        yield text
    finally:
        if text is not None:
            text.detach()
        if packed is not None:
            packed.close()
        if prefixed is not None:
            prefixed.detach()
        if path != STDIO:
            raw.close()


@contextmanager
def open_output(path: str | None) -> Iterator[TextIO]:
    """Write text to a file, or to standard output for None or ``-``.

    Files named ``*.gz`` are compressed.
    """
    if path is None or path == STDIO:
        yield sys.stdout
    elif path.endswith(".gz"):
        with open(path, "wb") as raw:
            # no time stamp and file name, so that equal content gives equal files
            with gzip.GzipFile("", "wb", compresslevel=6, fileobj=raw, mtime=0) as packed:
                with io.TextIOWrapper(packed, encoding="utf-8") as text:
                    yield text
    else:
        with open(path, "w", encoding="utf-8") as text:
            yield text
