"""Readers opened before a fork must not move each other.

A forked child shares the file position of the parent's open files, so a seek
followed by a read could return another record, without any error.
"""

import multiprocessing
import os
import random

import pytest

import chematic

pytestmark = pytest.mark.skipif(not hasattr(os, "fork"), reason="needs fork")


def _children(read, count=4):
    """Run ``read(seed)`` in forked children; each returns how many were wrong."""
    context = multiprocessing.get_context("fork")
    queue = context.Queue()

    def worker(seed):
        try:
            queue.put(read(seed))
        except BaseException as error:  # noqa: BLE001 - reported to the parent
            queue.put(repr(error))

    children = [context.Process(target=worker, args=(seed,)) for seed in range(count)]
    for child in children:
        child.start()
    results = [queue.get(timeout=120) for _ in children]
    for child in children:
        child.join()
    return results


def test_sdf_dataset_across_fork(tmp_path):
    path = tmp_path / "records.sdf"
    with open(path, "w") as out:
        for i in range(600):
            block = chematic.from_smiles("C" * (1 + i % 30) + "O").to_mol_block().split("\n")
            block[0] = f"mol{i}"
            out.write("\n".join(block).rstrip() + "\n$$$$\n")
    dataset = chematic.SdfDataset.open(path)

    def read(seed):
        order = random.Random(seed)
        picks = [order.randrange(len(dataset)) for _ in range(1500)]
        return sum(dataset[i].name != f"mol{i}" for i in picks)

    assert _children(read) == [0] * 4


@pytest.mark.parametrize("format", ["xtc", "trr", "dcd"])
def test_trajectory_reader_across_fork(tmp_path, format):
    frames = [
        {
            "positions": [[float(i), 0.25 * atom, 1.0] for atom in range(500)],
            "velocities": None,
            "forces": None,
            "cell": [[900.0, 0.0, 0.0], [0.0, 900.0, 0.0], [0.0, 0.0, 900.0]],
            "time_ps": float(i),
            "step": i,
        }
        for i in range(200)
    ]
    path = tmp_path / f"frames.{format}"
    path.write_bytes(chematic.write_trajectory(frames, format))
    reader = chematic.TrajectoryReader(path)
    assert len(reader) == 200

    def read(seed):
        order = random.Random(seed)
        picks = [order.randrange(200) for _ in range(500)]
        return sum(abs(reader[i]["positions"][0][0] - i) > 0.1 for i in picks)

    assert _children(read) == [0] * 4


def test_lazy_index_smiles_across_fork(tmp_path):
    smiles = ["C" * (1 + i % 40) + "O" for i in range(2000)]
    path = tmp_path / "index.snapshot"
    chematic.PreparedFingerprintIndex.from_smiles(smiles).save_snapshot(path)
    index = chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=len(smiles))

    def read(seed):
        return sum(index.get_smiles(i) != smiles[i] for i in range(0, len(smiles), 7))

    assert _children(read) == [0] * 4
