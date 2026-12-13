"""Regression checks for the toolkit landscape latency measurements."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bench_toolkit_landscape as landscape


class TimedRowsTest(unittest.TestCase):
    def test_peak_memory_uses_platform_specific_getrusage_units(self):
        self.assertEqual(landscape.peak_rss_mb(3 * 1024 * 1024, 'darwin'), 3)
        self.assertEqual(landscape.peak_rss_mb(3 * 1024, 'linux'), 3)

    def test_latency_includes_failed_rows_and_uses_nearest_rank(self):
        def run(value):
            if value is None:
                raise ValueError("invalid row")
            return value

        with patch.object(
            landscape.time, "perf_counter",
            side_effect=[0, 0, 1, 1, 5, 5, 7, 7, 10, 10],
        ):
            result = landscape.timed_rows([1, None, 2, 3], run, budget=60)

        self.assertEqual(result["rows"], 4)
        self.assertEqual(result["failures"], 1)
        self.assertEqual(result["us_per_row"], 2_500_000)
        self.assertEqual(result["row_latency_us"], {
            "p50": 2_000_000, "p95": 4_000_000, "p99": 4_000_000,
            "p99.9": 4_000_000, "max": 4_000_000,
        })

    def test_empty_input_has_no_latency_observations(self):
        result = landscape.timed_rows([], str, budget=60)
        self.assertEqual(result["row_latency_us"], {})
