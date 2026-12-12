import importlib.util
from pathlib import Path

PATH = Path(__file__).resolve().parents[1] / 'compare_three_fingerprint_outputs.py'
spec = importlib.util.spec_from_file_location('fingerprint_stream', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_rows_are_read_lazily_and_keep_blank_records():
    def lines():
        yield 'C\n'
        yield '\n'
        raise AssertionError('read beyond requested rows')
    rows = mod.corpus_rows(lines())
    assert next(rows) == 'C'
    assert next(rows) == ''


def test_lf_crlf_and_final_line_match_splitlines(tmp_path):
    path = tmp_path / 'rows.smi'
    path.write_bytes(b'C\r\n\nCC\rN')
    with path.open(encoding='utf-8', newline=None) as source:
        assert list(mod.corpus_rows(source)) == path.read_text().splitlines()


def test_unicode_and_control_line_boundaries_match_previous_reader(tmp_path):
    path = tmp_path / 'rows.smi'
    path.write_text('C\u2028CC\nN\x85O\v\fP\x1c\x1d\x1eS\u2029\n', encoding='utf-8')
    expected = path.read_text(encoding='utf-8').splitlines()
    with path.open(encoding='utf-8', newline=None) as source:
        assert list(mod.corpus_rows(source)) == expected
