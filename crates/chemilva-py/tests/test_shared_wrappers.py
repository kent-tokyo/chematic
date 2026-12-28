"""The chematic and chemilva wrappers share their code apart from additions and the extension loaded."""
from pathlib import Path

CRATES = Path(__file__).resolve().parents[2]


def test_wrappers_do_not_drift():
    for name in ("sds", "ghs", "regulatory"):
        legacy = (CRATES / f"chematic-py/python/chematic/{name}.py").read_text()
        new = (CRATES / f"chemilva-py/python/chemilva/{name}.py").read_text()
        # chemilva may add to a wrapper, never change the shared part.
        assert new.startswith(legacy.replace("from . import chematic as _ext", "from . import _native as _ext"))
