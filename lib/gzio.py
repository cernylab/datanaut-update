"""Text files that are gzip-compressed when their name ends with .gz (read and
written on the fly), plain otherwise; atomic writing via a temporary file."""
import gzip
import os


def open_text(path, mode="r", gz=None):
    """open() for text; gzip if gz is True, or if gz is None and the path ends with .gz."""
    if gz is None:
        gz = path.endswith(".gz")
    mode = mode.replace("t", "")
    if gz:
        return gzip.open(path, mode + "t", encoding="utf-8", compresslevel=6)
    return open(path, mode, encoding="utf-8", newline="" if "w" in mode else None)


class atomic_text:
    """with atomic_text(path) as f: ... - written to path + '.tmp', renamed at the end
    (compressed if path ends with .gz)."""

    def __init__(self, path):
        self.path, self.tmp = path, path + ".tmp"

    def __enter__(self):
        d = os.path.dirname(self.path)
        if d:
            os.makedirs(d, exist_ok=True)
        self.f = open_text(self.tmp, "w", gz=self.path.endswith(".gz"))
        return self.f

    def __exit__(self, exc_type, exc, tb):
        self.f.close()
        if exc_type is None:
            os.replace(self.tmp, self.path)
        else:
            os.remove(self.tmp)
        return False
