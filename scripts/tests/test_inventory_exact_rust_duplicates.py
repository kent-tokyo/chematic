"""Regression tests for the conservative lexical duplicate inventory."""
from pathlib import Path
import json
import subprocess
import sys

import pytest

from scripts.checks.inventory_exact_rust_duplicates import scan

ROOT = Path(__file__).resolve().parents[2]


def source(root, crate, name, text):
    path = root / 'crates' / crate / 'src' / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf-8')
    return path


def functions(root, left, right):
    source(root, 'first', 'lib.rs', f'fn a() {{\n{left}\n}}\n')
    source(root, 'second', 'lib.rs', f'fn b() {{\n{right}\n}}\n')
    return scan(root, 1)


def test_finds_same_body_across_files(tmp_path):
    report = functions(tmp_path, '    let n = 42;\n    n', '    let n = 42;\n    n')
    assert report['duplicate_groups'] == 1
    assert [row['function'] for row in report['groups'][0]['locations']] == ['a', 'b']
    assert report['groups'][0]['body_lines'] == 2


def test_distinct_literals_are_not_equal(tmp_path):
    assert functions(tmp_path, '    "one"', '    "two"')['duplicate_groups'] == 0


def test_distinct_comments_are_not_equal(tmp_path):
    assert functions(tmp_path, '    // one\n    1', '    // two\n    1')['duplicate_groups'] == 0


def test_multiline_string_whitespace_is_preserved(tmp_path):
    assert functions(tmp_path, '    r#"line\n x"#', '    r#"line\n  x"#')['duplicate_groups'] == 0


def test_same_file_alone_is_not_reported(tmp_path):
    source(tmp_path, 'first', 'lib.rs', 'fn a() { 1 }\nfn b() { 1 }\n')
    assert scan(tmp_path, 1)['duplicate_groups'] == 0


def test_inline_cfg_test_module_is_excluded(tmp_path):
    source(tmp_path, 'first', 'lib.rs', '#[cfg(test)] mod tests { fn a() { 1 } }\n')
    source(tmp_path, 'second', 'lib.rs', 'fn b() { 1 }\n')
    assert scan(tmp_path, 1)['duplicate_groups'] == 0


def test_braces_in_literals_and_nested_blocks(tmp_path):
    body = '    let x = "}";\n    if true { x } else { "{" }'
    assert functions(tmp_path, body, body)['duplicate_groups'] == 1


def test_minimum_lines_and_invalid_threshold(tmp_path):
    functions(tmp_path, '    let n = 42;\n    n', '    let n = 42;\n    n')
    assert scan(tmp_path, 3)['duplicate_groups'] == 0
    with pytest.raises(ValueError):
        scan(tmp_path, 0)


def test_output_is_deterministic(tmp_path):
    functions(tmp_path, '    let n = 42;\n    n', '    let n = 42;\n    n')
    assert scan(tmp_path, 1) == scan(tmp_path, 1)


def test_cli_writes_json_from_another_directory(tmp_path):
    functions(tmp_path, '    let n = 42;\n    n', '    let n = 42;\n    n')
    output = tmp_path / 'report.json'
    subprocess.run([sys.executable, str(ROOT / 'scripts/checks/inventory_exact_rust_duplicates.py'), '--root', str(tmp_path), '--min-lines', '1', '--output', str(output)], cwd=tmp_path, check=True)
    assert json.loads(output.read_text())['duplicate_groups'] == 1
