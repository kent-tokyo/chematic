"""The chematic and chemilva wrappers differ only in which extension they load."""
from pathlib import Path

CRATES = Path(__file__).resolve().parents[2]


def test_wrappers_do_not_drift():
    for name in ("sds", "ghs", "regulatory"):
        legacy = (CRATES / f"chematic-py/python/chematic/{name}.py").read_text()
        new = (CRATES / f"chemilva-py/python/chemilva/{name}.py").read_text()
        assert new == legacy.replace("from . import chematic as _ext", "from . import _native as _ext")
