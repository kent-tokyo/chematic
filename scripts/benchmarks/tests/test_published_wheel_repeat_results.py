import importlib.util
from pathlib import Path
import sys

import pytest

path = Path(__file__).resolve().parents[1] / 'compare_published_wheels.py'
sys.path.insert(0, str(path.parent))
spec = importlib.util.spec_from_file_location('wheel_benchmark_repeat', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_repeated_results_are_checked_without_retaining_extra_rounds():
    first = []
    module.retain_search_result(first, 0, [(3, 1.0)], 0)
    module.retain_search_result(first, 1, None, 0)
    module.retain_search_result(first, 0, [(3, 1.0)], 1)
    module.retain_search_result(first, 1, None, 1)
    assert first == [[(3, 1.0)], None]
    with pytest.raises(RuntimeError, match='query 0'):
        module.retain_search_result(first, 0, [(4, 1.0)], 2)
    with pytest.raises(RuntimeError, match='query 1'):
        module.retain_search_result(first, 1, [], 2)
