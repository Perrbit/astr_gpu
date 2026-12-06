"""Contract checks for the offline single-temperature mechanism generator."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
GENERATOR = ROOT / "scripts/generate_single_temperature_mechanism.py"
OUTPUT_NAMES = (
    "mechanism.json",
    "single_temperature_mechanism_data.h",
    "single_temperature_mechanism_data.F90",
)


@unittest.skipUnless(importlib.util.find_spec("cantera"), "requires offline Cantera")
class FixedMechanismGeneration(unittest.TestCase):
    def generate(self, source, phase, output):
        return subprocess.run(
            [sys.executable, str(GENERATOR), str(ROOT / "chemMech" / source),
             "--phase", phase, "--output", str(output)],
            check=False,
            capture_output=True,
            text=True,
        )

    def test_swappable_fixed_mechanisms(self):
        cases = (
            ("ES80_H2-8-16.xml", "gas", 8, 16, {"N2", "AR"}),
            ("Jachimowski88_H2-9-19.xml", "gas_mix", 9, 19, {"N2"}),
        )
        for source, phase, ns, nr, inactive in cases:
            with self.subTest(mechanism=source), tempfile.TemporaryDirectory() as directory:
                out = Path(directory)
                for name in ("initial", "repeat"):
                    result = self.generate(source, phase, out / name)
                    self.assertEqual(result.returncode, 0, result.stderr)
                for name in OUTPUT_NAMES:
                    self.assertEqual((out / "initial" / name).read_bytes(), (out / "repeat" / name).read_bytes())

                manifest = json.loads((out / "initial" / OUTPUT_NAMES[0]).read_bytes())
                data = manifest["data"]
                self.assertEqual(data["phase"], phase)
                self.assertEqual(data["reference_pressure"], 101325.)
                self.assertEqual(len(data["species"]), ns)
                self.assertEqual(len(data["reactions"]), nr)
                self.assertEqual({data["species"][s] for s in range(ns) if s not in data["active_species"]}, inactive)
                self.assertEqual(len(data["binary_diffusion"]), ns * (ns + 1) // 2)
                self.assertTrue(any(reaction["efficiencies"] for reaction in data["reactions"]))
                self.assertEqual(sum(reaction["reversible"] for reaction in data["reactions"]),
                                 nr if phase == "gas_mix" else 0)

                cpp = (out / "initial" / OUTPUT_NAMES[1]).read_text()
                fortran = (out / "initial" / OUTPUT_NAMES[2]).read_text()
                for content in (cpp, fortran):
                    self.assertIn(f"num_conserved = {5 + ns}", content)
                    self.assertIn(manifest["mechanism_digest"], content)

    def test_phase_without_transport_is_not_substituted(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "output"
            result = self.generate("Jachimowski88_H2-9-19.xml", "gas", out)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("mixture-averaged transport", result.stderr)
            self.assertFalse(out.exists())

    def test_unsupported_falloff_is_not_replaced_by_arrhenius(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "output"
            result = self.generate("modifiedSmooke-Doan18_CH4wOHs-19s-58.xml", "gas", out)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("unsupported rate", result.stderr)
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
