"""Verify the current C++ renderer through completed-step product catalogs."""

import json

import numpy as np
import pytest
from PIL import Image

from run_output_restart_validation import compare_fields, run_case
from test_insitu_device_products import resident_configuration
from test_runtime_catalog_images import ROOT, arguments, dynamic_image, image_segments


@pytest.mark.parametrize("ranks", [1, 2])
@pytest.mark.parametrize("pipeline", ["standard-device", "direct-device"])
def test_cpp_catalog_device_products(tmp_path, ranks, pipeline):
    args = arguments(tmp_path)
    config = resident_configuration(pipeline, "pinned", statistics=False, profile="velocity_slice")
    products = [
        dynamic_image("slice", "velocity-section"),
        dynamic_image("q_surface", "q-isosurface", field="velocity_magnitude"),
        dynamic_image("streamlines", "instantaneous-lines", field="velocity_magnitude"),
    ]
    common = dict(grid="32,32,32", insitu_config=config, postprocess_transport="pinned")
    off, _ = run_case(args, ROOT, "gpu", ranks, "off", 2, product_catalog_records=[], **common)
    on, _ = run_case(args, ROOT, "gpu", ranks, "products", 2, product_catalog_records=products, **common)
    checkpoint = "outdat/new/checkpoints/step000000000002/state.h5"
    compare_fields(off / checkpoint, on / checkpoint)
    assert "backend=cuda" in (on / "run.log").read_text()
    assert not list((off / "outdat").rglob("*.jpeg"))
    assert not list((on / "outdat").rglob("*.vtp"))
    assert not list((on / "outdat").rglob("*.pvtp"))

    segments = {path.parent.parent.name: path for path in image_segments(on)}
    assert set(segments) == {item["id"] for item in products}
    for item in products:
        segment = segments[item["id"]]
        for step in (0, 2):
            frame = f"frame.step{step:012d}"
            with Image.open(segment / f"{frame}.jpeg") as image:
                assert image.size == tuple(item["output"]["image_size"])
                pixels = np.asarray(image.convert("RGB"))
                assert np.count_nonzero(np.min(pixels, axis=2) < 200) > 100
            receipts = [json.loads(path.read_text()) for path in segment.glob(f"{frame}.rank*.json")]
            assert len(receipts) == ranks
            assert sum(receipt["product"]["local_cells"] for receipt in receipts) > 0
            for receipt in receipts:
                assert receipt["rendering_pipeline"] == pipeline
                assert receipt["geometry_host_bytes"] == receipt["field_d2h_bytes"] == 0
                assert receipt["product"]["image"] == "published"
