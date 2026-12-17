"""Order-independent fingerprints of fixed-width row hashes with bounded sort buffers."""

import hashlib
import heapq
from contextlib import ExitStack
from pathlib import Path


def records(f):
    while h := f.read(32):
        if len(h) != 32:
            raise IOError("Short sort record")
        yield h


class Bag:
    def __init__(self, folder, name, chunk=32768, fan=16):
        if chunk < 1 or fan < 2:
            raise ValueError("Invalid sort settings")
        self.base = Path(folder) / name
        self.buf = []
        self.chunk = chunk
        self.fan = fan
        self.n = 0

    def add(self, key):
        if len(key) != 32:
            raise ValueError("Expected SHA-256")
        self.buf.append(key)
        if len(self.buf) >= self.chunk:
            self.flush()

    def path(self, level, j):
        return self.base.with_suffix(f".{level}.{j}")

    def flush(self):
        self.buf.sort()
        self.path(0, self.n).write_bytes(b"".join(self.buf))
        self.buf.clear()
        self.n += 1

    def merged(self, level, lo, hi):
        with ExitStack() as stack:
            inputs = [
                stack.enter_context(self.path(level, i).open("rb"))
                for i in range(lo, hi)
            ]
            yield from heapq.merge(*(records(f) for f in inputs))

    def finish(self):
        n = self.n
        if not n:
            return summarize(sorted(self.buf))
        if self.buf:
            self.flush()
        n = self.n
        level = 0
        while n > self.fan:
            for j, lo in enumerate(range(0, n, self.fan)):
                hi = min(lo + self.fan, n)
                with self.path(level + 1, j).open("wb") as f:
                    f.writelines(self.merged(level, lo, hi))
                for i in range(lo, hi):
                    self.path(level, i).unlink()
            level += 1
            n = (n + self.fan - 1) // self.fan
        return summarize(self.merged(level, 0, n))


def summarize(items):
    previous = None
    h = hashlib.sha256()
    repeats = 0
    for item in items:
        repeats += item == previous
        h.update(item)
        previous = item
    return h.digest(), repeats
