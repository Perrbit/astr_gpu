"""Bounded read-only export and asymmetric-axis checks; no flow integration."""
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("checkpoint_export", ROOT / "scripts/output/export_checkpoint.py")
export = importlib.util.module_from_spec(spec)
spec.loader.exec_module(export)


def seal(path, names, magic):
    lines = [magic, str(len(names))]
    for name in names:
        size, crc = export.fingerprint(path / name)
        lines.append(f"{name} {size} {crc:016X}")
    return "\n".join(lines) + "\n"


def reseal(batch):
    names = ["state.h5", "control.bin", "RESOURCES"]
    (batch / "MANIFEST").write_text(seal(batch, names, "ASTR_CHECKPOINT_BUNDLE 1"))
    size, crc = export.fingerprint(batch / "MANIFEST")
    (batch / "COMPLETE").write_text(f"ASTR_COMPLETE_1 {size} {crc:016X}\n")


@pytest.fixture
def bundle(tmp_path):
    resource = tmp_path / "run/resources"
    batch = tmp_path / "run/checkpoints/step000000000012"
    resource.mkdir(parents=True)
    batch.mkdir(parents=True)
    k, j, i = np.indices((5, 7, 9))
    encoding = 100*i + 10*j + k
    for path, components, role in [(batch / "state.h5", 11, 2), (resource / "geometry.h5", 13, 1)]:
        times = np.array([0.012, 0.001, 0.001], dtype="<f8")
        if role == 1:
            times = np.array([0., 0., 1.], dtype="<f8")
        with h5py.File(path, "w") as handle:
            handle["identity"] = np.array([export.MAGIC, 2, 1, 9, 7, 5, components, 1,
                                            12 if role == 2 else 0, *times.view("<i8"), role], dtype="<i8")
            handle["partitions"] = np.array([0, 0, 0, 8, 6, 4, 0, 0], dtype="<i8")
            handle["rank_extras"] = np.empty(0, dtype="<f8")
            for component in range(1, components + 1):
                handle[f"q{component:04d}"] = (encoding + component/16).astype("<f8")
    (resource / "input.txt").write_text("synthetic\n8,6,4\nt,t,t\nt,f,f,f,f,f,f,f\n")
    (batch / "control.bin").write_bytes(b"synthetic control is not executed\n")
    (batch / "RESOURCES").write_text(seal(resource, ["geometry.h5", "input.txt"], "ASTR_SHARED_RESOURCES 1"))
    reseal(batch)
    return batch


def test_crc_ecma_reference():
    crc = 0
    for byte in b"123456789":
        crc = ((crc << 8) & export.MASK) ^ export.CRC_TABLE[(crc >> 56) ^ byte]
    assert crc == 0x6C40DF5F0B497347


def test_volume_and_slices_exact_readback(bundle, tmp_path):
    original = {p: (export.fingerprint(p), p.stat().st_mtime_ns) for p in bundle.parent.parent.rglob("*") if p.is_file()}
    output = tmp_path / "export"
    report = export.export_checkpoint(bundle, output, slices=[("i", 4), ("j", 2), ("k", 1), ("k", 1)], buffer_bytes=113)
    assert report["complete_step"] == 12 and report["time"] == 0.012
    assert report["peak_controlled_array_bytes"] <= 113
    assert report["slices"] == [["i", 4], ["j", 2], ["k", 1]]
    with h5py.File(bundle / "state.h5") as source, h5py.File(output / "volume.h5") as volume, h5py.File(output / "slices.h5") as planes:
        for name, component in export.FIELDS.items():
            expected = source[f"q{component:04d}"][:]
            assert np.array_equal(volume[name][:], expected)
            assert np.array_equal(planes["i000000000004"][name][:], expected[:, :, 4])
            assert np.array_equal(planes["j000000000002"][name][:], expected[:, 2, :])
            assert np.array_equal(planes["k000000000001"][name][:], expected[1, :, :])
        assert volume["density"].shape == (5, 7, 9)
    xml = ET.parse(output / "volume.xdmf")
    assert xml.find(".//Topology").attrib == {"TopologyType": "3DSMesh", "Dimensions": "5 7 9"}
    assert xml.find(".//Geometry").attrib["GeometryType"] == "XYZ"
    assert xml.find(".//Attribute[@Name='velocity']/DataItem").attrib["Dimensions"] == "5 7 9 3"
    assert all((export.fingerprint(p), p.stat().st_mtime_ns) == before for p, before in original.items())
    assert sum(p.stat().st_size for p in tmp_path.rglob("*") if p.is_file()) <= 4*1024**2
    with pytest.raises(FileExistsError):
        export.export_checkpoint(bundle, output)


def test_slice_only_is_bounded_and_independent(bundle, tmp_path):
    output = tmp_path / "planes"
    report = export.export_checkpoint(bundle, output, volume=False, slices=[("i", 8)], buffer_bytes=18)
    assert report["field_read_bytes"] == 5*7*9*8  # 3 coordinates plus 6 basic fields.
    assert report["peak_controlled_array_bytes"] == 18
    assert not (output / "volume.h5").exists()
    assert (output / "COMPLETE.json").is_file()
    moved = tmp_path / "moved"
    shutil.copytree(bundle.parent.parent, moved)
    export.export_checkpoint(moved / "checkpoints" / bundle.name, tmp_path / "moved_export", volume=False, slices=[("j", 0)])


@pytest.mark.parametrize('width', [4, 8])
def test_native_precision_volume_and_slices(bundle, tmp_path, width):
    dtype = np.dtype(f'<f{width}')
    resources = bundle.parent.parent / 'resources'
    for path in (bundle / 'state.h5', resources / 'geometry.h5'):
        with h5py.File(path, 'r+') as source:
            header = source['identity'][:]
            times = header[9:12].view('<f8').astype(dtype)
            header[1] = 3
            header[9:12] = times.view(f'<i{width}').astype('<i8')
            source['identity'][:] = header
            source['numerical_kind_bytes'] = np.array([width], dtype='<i8')
            for name in [key for key in source if key.startswith('q') or key == 'rank_extras']:
                values = source[name][:].astype(dtype)
                del source[name]
                source[name] = values
    (bundle / 'RESOURCES').write_text(seal(resources, ['geometry.h5', 'input.txt'], 'ASTR_SHARED_RESOURCES 1'))
    reseal(bundle)
    output = tmp_path / 'native_export'
    report = export.export_checkpoint(bundle, output, slices=[('j', 2)], buffer_bytes=37)
    assert report['numerical_precision'] == f'fp{width * 8}'
    assert report['time'] == float(np.asarray(0.012, dtype=dtype))
    assert report['peak_controlled_array_bytes'] <= 37
    for filename in ('volume', 'slices'):
        with h5py.File(output / (filename + '.h5')) as target, h5py.File(bundle / 'state.h5') as source:
            group = target if filename == 'volume' else target['j000000000002']
            for name in (*export.FIELDS, 'velocity', 'coordinates'):
                assert group[name].dtype == dtype
            for name, component in export.FIELDS.items():
                expected = source[f'q{component:04d}'][:]
                if filename == 'slices':
                    expected = expected[:, 2, :]
                assert group[name][:].tobytes() == expected.tobytes()
        xml = ET.parse(output / (filename + '.xdmf'))
        assert all(node.attrib['Precision'] == str(width) for node in xml.findall('.//DataItem'))


@pytest.fixture
def air5_bundle(bundle):
    with h5py.File(bundle / "state.h5", "r+") as handle:
        encoding = handle["q0001"][:] - 1/16
        handle["identity"][6] = 34
        handle["identity"][12] = 7
        handle["metadata"] = np.array([1, 1], dtype="<i8")
        for component in range(12, 35):
            handle[f"q{component:04d}"] = (encoding + component/16).astype("<f8")
    resource = bundle.parent.parent / "resources"
    (resource / "input.txt").write_text("synthetic\n8,6,4\nt,t,t\nf,f,f,f,f,f,f,f\n")
    (bundle / "RESOURCES").write_text(seal(resource, ["geometry.h5", "input.txt"], "ASTR_SHARED_RESOURCES 1"))
    reseal(bundle)
    return bundle


def test_air5_reference_only(air5_bundle, tmp_path, monkeypatch):
    with h5py.File(air5_bundle / "state.h5", "r+") as handle:
        handle["identity"][6] = 35
        handle["q0035"] = handle["q0001"][:]
    reseal(air5_bundle)

    def unexpected_field_copy(*args, **kwargs):
        pytest.fail("reference export cannot copy field data")

    monkeypatch.setattr(export, "copy_field", unexpected_field_copy)
    output = tmp_path / "reference"
    report = export.export_checkpoint(air5_bundle, output, units="si", reference_only=True,
                                      slices=[("i", 4), ("j", 2), ("k", 1)])
    assert report["complete_step"] == 12 and report["time"] == 0.012
    assert report["requires_source_checkpoint"]
    assert report["field_read_bytes"] == report["data_file_bytes"] == 0
    assert {file.name for file in output.iterdir()} == {"volume.xdmf", "slices.xdmf", "views.h5", "COMPLETE.json"}
    state = air5_bundle / "state.h5"
    geometry = air5_bundle.parent.parent / "resources/geometry.h5"
    with h5py.File(output / "views.h5") as views, h5py.File(state) as src, h5py.File(geometry) as geo:
        for xml_file in ("volume.xdmf", "slices.xdmf"):
            for grid in ET.parse(output / xml_file).findall(".//Grid[@GridType='Uniform']"):
                label = grid.get("Name")
                selection = [slice(None)] * 3
                if label != "volume":
                    selection[2 - "ijk".index(label[0])] = int(label[1:])
                selection = tuple(selection)
                group = views[label]
                for node in grid.findall(".//DataItem"):
                    file_name, dataset = node.text.split(":")
                    assert file_name == "views.h5"
                    assert views[dataset].is_virtual and views[dataset].id.get_storage_size() == 0
                for component in export.COORDINATES.values():
                    np.testing.assert_array_equal(group["coordinates"][..., component - 1],
                                                  geo[f"q{component:04d}"][selection])
                for name, component in export.AIR5_FIELDS.items():
                    np.testing.assert_array_equal(group[name][:], src[f"q{component:04d}"][selection])


@pytest.mark.parametrize("volume", [True, False])
def test_air5_cached_fields_exact_readback(air5_bundle, tmp_path, volume):
    original = {p: (export.fingerprint(p), p.stat().st_mtime_ns)
                for p in air5_bundle.parent.parent.rglob("*") if p.is_file()}
    output = tmp_path / "air5_export"
    planes = [("i", 4), ("j", 2), ("k", 1)]
    report = export.export_checkpoint(air5_bundle, output, volume=volume, slices=planes,
                                      buffer_bytes=113, units="si")
    assert report["fields"] == list(export.AIR5_FIELDS)
    assert report["species_order"] == ["N2", "O2", "N", "O", "NO"]
    assert report["source_role"] == 7 and report["peak_controlled_array_bytes"] <= 113
    shape = (5, 7, 9)
    nodes = int(np.prod(shape)) if volume else 0
    nodes += 5*7 + 5*9 + 7*9
    assert report["field_read_bytes"] == nodes * (3+12)*8
    with h5py.File(air5_bundle / "state.h5") as source, h5py.File(output / "slices.h5") as slices:
        for name, component in export.AIR5_FIELDS.items():
            expected = source[f"q{component:04d}"][:]
            assert np.array_equal(slices["i000000000004"][name][:], expected[:, :, 4])
            assert np.array_equal(slices["j000000000002"][name][:], expected[:, 2, :])
            assert np.array_equal(slices["k000000000001"][name][:], expected[1, :, :])
        expected_velocity = np.stack([source[f"q{component:04d}"][:] for component in (24, 25, 26)], axis=-1)
        assert np.array_equal(slices["i000000000004/velocity"][:], expected_velocity[:, :, 4])
        if volume:
            with h5py.File(output / "volume.h5") as fields:
                for name, component in export.AIR5_FIELDS.items():
                    assert np.array_equal(fields[name][:], source[f"q{component:04d}"][:])
                assert np.array_equal(fields["velocity"][:], expected_velocity)
    xml = ET.parse(output / "slices.xdmf")
    names = [a.attrib["Name"] for a in xml.findall(".//Grid[@Name='i000000000004']/Attribute")]
    assert names == list(export.AIR5_FIELDS) + ["velocity"]
    assert all((export.fingerprint(p), p.stat().st_mtime_ns) == before for p, before in original.items())
    assert sum(p.stat().st_size for p in tmp_path.rglob("*") if p.is_file()) <= 4*1024**2


@pytest.mark.parametrize("defect", ["metadata", "components", "nan", "dimensionless"])
def test_invalid_air5_source_rejected(air5_bundle, tmp_path, defect):
    with h5py.File(air5_bundle / "state.h5", "r+") as source:
        if defect == "metadata":
            source["metadata"][1] = 2
        elif defect == "components":
            source["identity"][6] = 33
        elif defect == "nan":
            source["q0029"][0, 0, 0] = np.nan
    units = "si"
    if defect == "dimensionless":
        resource = air5_bundle.parent.parent / "resources"
        (resource / "input.txt").write_text("synthetic\n8,6,4\nt,t,t\nt,f,f,f,f,f,f,f\n")
        (air5_bundle / "RESOURCES").write_text(seal(resource, ["geometry.h5", "input.txt"], "ASTR_SHARED_RESOURCES 1"))
        units = "dimensionless"
    reseal(air5_bundle)
    output = tmp_path / "invalid_air5"
    with pytest.raises(ValueError):
        export.export_checkpoint(air5_bundle, output, units=units)
    assert not (output / "COMPLETE.json").exists()


@pytest.mark.parametrize("defect", ["missing", "phase", "role", "fp32", "nan", "symlink", "external"])
def test_invalid_source_rejected(bundle, tmp_path, defect):
    if defect == "missing":
        (bundle / "COMPLETE").unlink()
    elif defect == "symlink":
        data = bundle / "state.h5"
        data.rename(bundle / "real_state.h5")
        data.symlink_to("real_state.h5")
    else:
        with h5py.File(bundle / "state.h5", "r+") as handle:
            if defect == "phase":
                handle["identity"][2] = 0
            elif defect == "role":
                handle["identity"][12] = 1
            elif defect == "nan":
                handle["q0006"][0, 0, 0] = np.nan
            else:
                data = handle["q0006"][:]
                del handle["q0006"]
                if defect == "fp32":
                    handle["q0006"] = data.astype("<f4")
                else:
                    handle["q0006"] = h5py.ExternalLink("other.h5", "data")
        reseal(bundle)
    output = tmp_path / "bad_export"
    with pytest.raises((ValueError, FileNotFoundError)):
        export.export_checkpoint(bundle, output, buffer_bytes=1024)
    assert not (output / "COMPLETE.json").exists()


@pytest.mark.parametrize("version", [1, 2])
def test_checkpoint_export_does_not_fingerprint(bundle, tmp_path, monkeypatch, version):
    if version == 2:
        for name, kind in (("MANIFEST", "ASTR_CHECKPOINT_BUNDLE"), ("RESOURCES", "ASTR_SHARED_RESOURCES")):
            members = export.entries(bundle / name, kind + " 1")
            (bundle / name).write_text(kind + " 2\n" + str(len(members)) + "\n" + "\n".join(members) + "\n")
        (bundle / "COMPLETE").write_text("ASTR_COMPLETE_2\n")

    def unexpected_fingerprint(path):
        raise AssertionError(f"checkpoint payload was fingerprinted: {path}")

    monkeypatch.setattr(export, "fingerprint", unexpected_fingerprint)
    export.export_checkpoint(bundle, tmp_path / "export_without_checksums", buffer_bytes=1024)


@pytest.mark.parametrize("slice", [("i", 9), ("j", -1), ("k", 5), ("x", 0), ("ij", 0)])
def test_slice_bounds_rejected(bundle, tmp_path, slice):
    with pytest.raises(ValueError):
        export.export_checkpoint(bundle, tmp_path / "bad_export", slices=[slice])
    assert not (tmp_path / "bad_export").exists()


def test_unit_mismatch_and_source_tree_output_rejected(bundle, tmp_path):
    with pytest.raises(ValueError, match="unit declaration"):
        export.export_checkpoint(bundle, tmp_path / "wrong_units", units="si")
    with pytest.raises(ValueError, match="outside its source run"):
        export.export_checkpoint(bundle, bundle / "nested_export")
    assert not (tmp_path / "wrong_units").exists()
    assert not (bundle / "nested_export").exists()


def test_failed_completion_is_not_published(bundle, tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise OSError("injected completion write failure")
    monkeypatch.setattr(export.json, "dump", fail)
    output = tmp_path / "failed_export"
    with pytest.raises(OSError, match="injected completion"):
        export.export_checkpoint(bundle, output, volume=False, slices=[("i", 4)])
    assert not (output / "COMPLETE.json").exists()


@pytest.mark.parametrize("backend", ["cpu", "gpu"])
def test_installed_output_tools_are_self_contained(backend, tmp_path):
    variable = "ASTR_OUTPUT_INSTALL_" + backend.upper() + "_BUILD"
    default = "build_release_restart_cpu" if backend == "cpu" else "build_gpu_probe"
    build = Path(os.environ.get(variable, str(ROOT / default))).resolve()
    assert (build / "CMakeCache.txt").is_file(), f"configure root CMake first: {build}"
    prefix = tmp_path / "installation"
    completed = subprocess.run(
        ["cmake", "--install", str(build), "--prefix", str(prefix),
         "--component", "OutputTools"],
        cwd=tmp_path, capture_output=True, text=True, timeout=60,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    files = list(prefix.rglob("*"))
    files = [path for path in files if path.is_file()]
    expected = {
        "README.md", "export_checkpoint.py", "repair_series.py", "combine_series.py",
        "merge_statistics_segments.py",
        "input.output.tgv.example", "input.output.tgv.derived.example",
        "input.output.air5.derived.example",
    }
    assert {path.name for path in files} == expected
    assert len(files) == len(expected)
    assert len({path.parent for path in files}) == 1
    assert sum(path.stat().st_size for path in files) <= 4 * 1024**2
    for path in files:
        assert not path.is_symlink()
        assert path.read_bytes() == (ROOT / "scripts/output" / path.name).read_bytes()
        if path.suffix == ".py":
            help_result = subprocess.run(
                [sys.executable, str(path), "--help"], cwd=tmp_path,
                capture_output=True, text=True, timeout=30,
            )
            assert help_result.returncode == 0, help_result.stdout + help_result.stderr
            assert "usage:" in help_result.stdout
