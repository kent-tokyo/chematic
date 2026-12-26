"""The SDF readers parse ahead on several threads; callers must not see it."""

import multiprocessing
import subprocess
import sys

import pytest

import chematic


def block(name, bad=False):
    counts = "not a counts line" if bad else "  2  1  0  0  0  0  0  0  0  0999 V2000"
    atom = "    {x}.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0"
    return "\n".join(
        [name, "", "", counts, atom.format(x=0), atom.format(x=1), "  1  2  1  0", "M  END", "$$$$", ""]
    )


@pytest.fixture
def library(tmp_path):
    path = tmp_path / "library.sdf"
    path.write_text("".join(block(f"m{i}", bad=i in (3, 700)) for i in range(1200)))
    return path


GOOD = [f"m{i}" for i in range(1200) if i not in (3, 700)]


def test_records_keep_file_order(library):
    assert [r.name for r in chematic.iter_sdf(library)] == GOOD
    batches = chematic.iter_sdf_batched(library, batch_size=7)
    assert [r.name for batch in batches for r in batch] == GOOD


def test_supplier_reports_a_bad_record_in_its_place(library):
    lenient = list(chematic.SDMolSupplier(library, strictParsing=False))
    assert [i for i, mol in enumerate(lenient) if mol is None] == [3, 700]
    assert len(lenient) == 1200

    strict = chematic.SDMolSupplier(library)
    assert [next(strict).GetProp("_Name") for _ in range(3)] == ["m0", "m1", "m2"]
    with pytest.raises(ValueError):
        next(strict)
    assert next(strict).GetProp("_Name") == "m4"


def _count(path):
    return sum(1 for _ in chematic.iter_sdf(path))


@pytest.mark.skipif(sys.platform == "win32", reason="fork is not available")
def test_forked_child_can_read_after_the_parent(library):
    assert _count(library) == len(GOOD)
    with multiprocessing.get_context("fork").Pool(2) as pool:
        assert pool.map_async(_count, [library, library]).get(60) == [len(GOOD)] * 2


@pytest.mark.skipif(sys.platform == "win32", reason="fork is not available")
def test_fork_in_the_middle_of_a_read(library):
    records = chematic.iter_sdf(library)
    # Far enough in that the next batch is being parsed in the background.
    head = [next(records).name for _ in range(30)]
    queue = multiprocessing.get_context("fork").Queue()
    child = multiprocessing.get_context("fork").Process(
        target=lambda: queue.put([r.name for r in records])
    )
    child.start()
    assert head + queue.get(timeout=60) == GOOD
    child.join(60)


FORK_TWICE = """
import os, sys, threading, warnings
import chematic

warnings.simplefilter("ignore", DeprecationWarning)  # fork with threads
path = sys.argv[1]
stop = False

def read():
    while not stop:
        sum(1 for _ in chematic.iter_sdf(path))

reader = threading.Thread(target=read)
reader.start()
for _ in range(200):
    child = os.fork()
    if child == 0:
        grandchild = os.fork()
        if grandchild == 0:
            os._exit(0)
        os.waitpid(grandchild, 0)
        os._exit(0)
    assert os.waitpid(child, 0)[1] == 0
stop = True
reader.join()
"""


@pytest.mark.skipif(sys.platform == "win32", reason="fork is not available")
def test_a_child_can_fork_after_a_fork_during_reads(library):
    subprocess.run([sys.executable, "-c", FORK_TWICE, str(library)], check=True, timeout=120)


def test_checked_reader_keeps_positions_across_batches(library):
    items = list(chematic.iter_sdf_checked(library))
    assert [index for index, _, _ in items] == list(range(1200))
    assert [index for index, record, error in items if error] == [3, 700]
    assert [record.name for _, record, _ in items if record] == GOOD


def test_checked_reader_stops_where_a_limit_is_met(library):
    items = list(chematic.iter_sdf_checked(library, max_records=900))
    assert len(items) == 901
    assert [record.name for _, record, _ in items if record] == [n for n in GOOD if int(n[1:]) < 900]
    assert items[-1][1] is None and "exceeds limit 900" in items[-1][2]
