"""The code cells of the name-to-NMR notebook run against this build."""

import json
from pathlib import Path

NOTEBOOK = Path(__file__).resolve().parents[3] / "notebooks" / "name_to_nmr.ipynb"


def test_name_to_nmr_notebook_runs(capsys):
    cells = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
    namespace: dict = {}
    for cell in cells:
        source = "".join(cell["source"])
        if cell["cell_type"] != "code" or source.startswith("%"):
            continue
        exec(compile(source, str(NOTEBOOK), "exec"), namespace)  # noqa: S102
    assert namespace["mol"].formula == "C9H11NO2"
    # An aromatic ester ranks first and ethanol last.
    assert namespace["scores"][0][1].endswith("benzoate")
    assert namespace["scores"][-1][1] == "ethanol"
