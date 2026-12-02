import json
import unittest

from check_cpp_mb9_catalog import product_timings


class CatalogTimingTest(unittest.TestCase):
    def test_separates_native_and_python_durations_by_product_step_and_rank(self):
        lines = []
        for step in (0, 2):
            for rank in (0, 1):
                for name in ("wall-pressure", "q-surface"):
                    lines.append(f"ASTR_RUNTIME_STAGE_TIMING rank={rank} id={name} step={step} "
                                 "native_local_seconds=0.015 consensus_seconds=0.002 "
                                 "consumer_inclusive_seconds=0.08 status=0")
                lines.append("ASTR_INSITU_PIPELINE_TIMING " + json.dumps({
                    "rank": rank, "step": step, "product": "q-surface",
                    "seconds": {"render_inclusive": 0.03, "image_encoding": 0.02}}))
        report = product_timings("\n".join(lines), 2, {"wall-pressure", "q-surface"})
        self.assertEqual(report["q-surface"][2][1]["pipeline_seconds"]["render_inclusive"], 0.03)
        self.assertEqual(report["q-surface"][2][1]["consumer_inclusive_seconds"], 0.08)
        self.assertEqual(report["wall-pressure"][0][0]["native_local_seconds"], 0.015)
        self.assertNotIn("pipeline_seconds", report["wall-pressure"][0][0])


if __name__ == "__main__":
    unittest.main()
