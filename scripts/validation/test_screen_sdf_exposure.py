"""Record boundary tests for the coordinate-blind SDF screen."""
import unittest
from screen_sdf_exposure import records


class SdfRecordsTest(unittest.TestCase):
    def test_preserves_blank_title_and_separator_boundaries(self):
        raw = b'\nfirst\r\n$$$$\r\nsecond\n$$$$\n'
        self.assertEqual(list(records(raw)), [b'\nfirst\r\n$$$$\r\n', b'second\n$$$$\n'])

    def test_rejects_truncated_record(self):
        with self.assertRaisesRegex(ValueError, 'unterminated'):
            list(records(b'first\n$$$$\nsecond\n'))

    def test_ignores_trailing_whitespace_after_final_record(self):
        self.assertEqual(list(records(b'first\n$$$$\n\r\n')), [b'first\n$$$$\n'])


if __name__ == '__main__':
    unittest.main()
