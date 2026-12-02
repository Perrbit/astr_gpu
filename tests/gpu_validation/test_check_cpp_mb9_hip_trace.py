import unittest

from check_cpp_mb9_hip_trace import check_render_traffic, check_trace_termination, measure_products


def image_catalog(product_id, kind):
    return [{}, {"id": product_id, "kind": kind, "output": {"channel": "image"}}]


def product_windows(product_id, offset=0):
    return "".join(
        f"ASTR_DCU_PRODUCT_WINDOW rank=0 id={product_id} step={step} begin_ns={base} "
        f"prepared_ns={base+1} render_ns={base+2} end_ns={base+3}\n"
        for step, base in [(0, 10+offset), (2, 20+offset)]
    )


class CheckMb9HipTraceTest(unittest.TestCase):
    def test_reported_tracee_abort_is_not_a_clean_profile(self):
        stderr = "\x1b[31mHIP_PROF [2026-12-02 18:34:15.400863] [15169] [ERROR]: terminated by signal: 6\n\x1b[m"
        with self.assertRaisesRegex(ValueError, "rank 0: hipprof tracee terminated by signal 6"):
            check_trace_termination(stderr, 0)

    def test_nonfatal_diagnostics_do_not_imply_signal_termination(self):
        check_trace_termination("Note: The following floating-point exceptions are signalling: IEEE_DENORMAL\n", 1)

    def test_shared_wall_selection_is_not_attributed_to_each_chart(self):
        log = product_windows("wall-pressure") + product_windows("wall-shear", 4)
        for step in (0, 2):
            log += f"ASTR_INSITU_STAGE_TIMING runtime_wall_capture {step} 0  2.5000000000000000E-004\n"
            log += f"ASTR_INSITU_STAGE_TIMING runtime_wall_select_reduce {step} 0  1.2500000000000000E-005\n"
            log += (f"ASTR_RUNTIME_WALL_GROUP rank=0 step={step} source=0 selected_lines=1 "
                    "selected_line_d2h_bytes=432\n")
        catalog = image_catalog("wall-pressure", "wall_curve") + image_catalog("wall-shear", "wall_curve")[1:]
        result = check_render_traffic(log, 0, measure_products(log, 0, []), catalog, True)
        self.assertEqual(len(result["products"]), 4)
        self.assertEqual([item["step"] for item in result["shared_wall_extraction"]], [0, 2])
        for item in result["shared_wall_extraction"]:
            self.assertEqual(item["selected_line_d2h_bytes"], 432)
            self.assertEqual(item["selection_and_reduce_seconds"], 1.25e-5)
            self.assertEqual(item["capture_seconds"], 2.5e-4)

    def test_volume_images_still_require_device_kernel_evidence(self):
        log = product_windows("q-surface")
        with self.assertRaisesRegex(ValueError, "no device kernel"):
            check_render_traffic(log, 0, measure_products(log, 0, []),
                                 image_catalog("q-surface", "isosurface"), True)


if __name__ == "__main__":
    unittest.main()
