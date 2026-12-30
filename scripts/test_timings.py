# /// script
# requires-python = ">=3.12"
# dependencies = ["pandas==3.1.2", "numpy==2.5.5"]
# ///
"""Tests of trial order, validation and aggregation."""
import tempfile
import unittest
from pathlib import Path

from bench_full import trials
from perf_data import best, sweep


class Timings(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run_dir = Path(tmp.name)

    def test_order(self):
        tools = ["skope", "sylph", "sourmash"]
        schedule = list(trials(tools))
        for rep in (1, 2, 3):
            order = [tool for n, tool in schedule if n == rep]
            self.assertCountEqual(order, tools)
            self.assertEqual(order[0], tools[rep - 1])

    def test_fastest_time_and_lowest_peak_are_independent(self):
        path = self.run_dir / "threads.tsv"
        header = "tool\tsample\tthreads\trep\tbases\twall_s\trss_mb\n"
        rows = [f"{tool}\ton\t1\t{i}\t6000000000\t{wall}\t{rss}\n"
                for tool in ("skope", "sylph", "sourmash")
                for i, (wall, rss) in enumerate([(5, 7), (2, 9), (3, 4)], 1)]
        path.write_text(header + "".join(rows))
        df = best("threads", self.run_dir)
        self.assertEqual(len(df), 3)
        self.assertEqual(df.wall_s.tolist(), [2]*3)
        self.assertEqual(df.rss_mb.tolist(), [4]*3)
        self.assertEqual(df.gbp_per_s.tolist(), [3]*3)
        for broken in (rows[:-1], rows + rows[:1], [rows[1], *rows[1:]], [rows[0].replace("5\t7", "\t7"), *rows[1:]]):
            path.write_text(header + "".join(broken))
            with self.assertRaises(ValueError):
                best("threads", self.run_dir)

    def test_build_and_both_queries_have_separate_winners(self):
        (self.run_dir / "sweep.tsv").write_text(
            "tool\tkmers\trep\tbuild_s\tbuild_rss_mb\tquery_s_on\tquery_rss_mb_on\tbases_on\tquery_s_off\tquery_rss_mb_off\tbases_off\n"
            "sylph\t1000\t1\t1\t8\t5\t7\t6000000000\t6\t8\t6000000000\n"
            "sylph\t1000\t2\t2\t7\t2\t9\t6000000000\t5\t6\t6000000000\n"
            "sylph\t1000\t3\t3\t9\t4\t8\t6000000000\t3\t9\t6000000000\n")
        build, queries = sweep(self.run_dir)
        self.assertEqual(build.build_s.item(), 1)
        self.assertEqual(build.build_rss_mb.item(), 7)
        self.assertEqual(queries.query_gbp_per_s.tolist(), [3, 2])
        self.assertEqual(queries.query_rss_gb.tolist(), [.007, .006])


if __name__ == "__main__":
    unittest.main()
