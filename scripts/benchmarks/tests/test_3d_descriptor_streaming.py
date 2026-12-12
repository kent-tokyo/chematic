import gzip
import importlib.util
from pathlib import Path

PATH = Path(__file__).resolve().parents[1] / 'check_3d_descriptors_corpus.py'
spec = importlib.util.spec_from_file_location('check_3d_stream', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_streams_records_and_keeps_final_unterminated_record(tmp_path):
    path = tmp_path / 'data.sdf.gz'
    with gzip.open(path, 'wt', newline='') as target:
        target.write('first\r\n$$$$\r\n\r\n$$$$\r\nsecond\r\n')
    with gzip.open(path, 'rt', newline=None) as source:
        assert list(mod.iter_sdf_blocks(source)) == ['first\n', 'second\n']


def test_yields_without_reading_the_remaining_file():
    def lines():
        yield 'one\n'
        yield '$$$$\n'
        raise AssertionError('read beyond the first record')
    assert next(mod.iter_sdf_blocks(lines())) == 'one\n'
