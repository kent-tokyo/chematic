"""File identity and input sampling for benchmark scripts."""

import hashlib
import io
import os
from pathlib import Path


def paths_alias(first, second):
    """Detect identical paths, symlinks and hard links, including missing paths."""
    first, second = Path(first), Path(second)
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def read_sample(path, limit, label):
    """Hash the complete input and retain the requested nonempty records."""
    rows = []
    with path.open('rb') as source:
        before = os.fstat(source.fileno())
        digest = hashlib.file_digest(source, 'sha256').hexdigest()
        source.seek(0)
        with io.TextIOWrapper(source, encoding='utf-8', errors='surrogateescape', newline=None) as text:
            for line in text:
                fields = line.encode('utf-8', errors='surrogateescape').split()
                if fields:
                    rows.append(fields[0].decode('utf-8'))
                    if len(rows) == limit:
                        break
            after = os.fstat(text.buffer.fileno())
        identity = lambda stat: (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        if identity(before) != identity(after):
            raise RuntimeError(f'{label} changed while reading the benchmark sample')
    return rows, digest
