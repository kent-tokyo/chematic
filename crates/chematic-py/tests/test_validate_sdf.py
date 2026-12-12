import gzip

import chematic

GOOD = """ethanol
  test

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
$$$$
"""

BROKEN = """broken
  test

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0
M  END
$$$$
"""

PENTAVALENT = "pentavalent\n  test\n\n  6  5  0  0  0  0  0  0  0  0999 V2000\n" + "".join(
    f"{x:10.4f}{y:10.4f}    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    for x, y in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (0.5, 0.5)]
) + "".join(f"  1{i:3d}  1  0\n" for i in range(2, 7)) + "M  END\n$$$$\n"


def test_validate_sdf_classifies_and_reconstructs(tmp_path):
    source = GOOD + BROKEN + GOOD + PENTAVALENT
    path = tmp_path / "in.sdf"
    path.write_bytes(source.encode())
    validator = chematic.validate_sdf(path)
    records = list(validator)
    assert [r.status for r in records] == ["accepted", "rejected", "accepted", "rejected"]
    assert records[1].issues[0]["code"] == "malformed_record"
    assert records[3].issues[0]["code"] == "invalid_valence"
    assert records[2].line == GOOD.count("\n") + BROKEN.count("\n") + 1
    assert b"".join(r.raw for r in records) == source.encode()
    summary = validator.summary
    assert summary["records"] == 4
    assert summary["rejected"] == 2
    assert summary["rejected_by_code"] == {"invalid_valence": 1, "malformed_record": 1}
    assert records[0].record is None


def test_validate_sdf_keep_records_and_gzip(tmp_path):
    path = tmp_path / "in.sdf.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(GOOD + PENTAVALENT)
    records = list(chematic.validate_sdf(path, keep_records=True, chemistry=False))
    assert [r.accepted for r in records] == [True, True]
    assert records[0].record.name == "ethanol"
