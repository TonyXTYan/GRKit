#!/usr/bin/env python3
"""Synthetic edge cases for the stellar hydro validation and remnant reports."""
import csv
import importlib.util
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("hydro_checks", ROOT / "tests" / "hydro_checks.py")
hydro = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hydro)


class TestSodCoverage(unittest.TestCase):
    def check(self, indices):
        sample, _, _ = hydro.riemann(1, 0, 1, 0.125, 0, 0.1, 1.4)
        with tempfile.TemporaryDirectory() as work:
            def fake_run(_args, _cwd):
                with open(os.path.join(work, "sod.csv"), "w", newline="") as output:
                    writer = csv.writer(output)
                    writer.writerow(["x", "rho", "vx", "P"])
                    for k in indices:
                        x = -0.25 + (k + 0.5) * 0.7 / 35
                        writer.writerow([x, *sample(x / 0.2)])
            with patch.object(hydro, "run", fake_run):
                return hydro.sod("unused", work, True)

    def test_header_only_fails(self):
        self.assertFalse(self.check([])["pass"])

    def test_incomplete_window_fails_even_with_exact_values(self):
        self.assertFalse(self.check(range(22))["pass"])
        self.assertFalse(self.check(range(0, 35, 4))["pass"])

    def test_complete_exact_samples_pass(self):
        self.assertTrue(self.check(range(35))["pass"])


class TestRemnant(unittest.TestCase):
    def run_checkpoint(self, velocities):
        return self.report([(x, 0, 0, vx, 0, 0, 0, 1, 1, -1, 0.5, origin) for x, vx, origin in zip((-1.0, 1.0), velocities, (0.0, 1.0))])

    def report(self, rows):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "synthetic.bin"
            path.write_bytes(struct.pack("<i", len(rows)) + b"".join(struct.pack("<12d", *r) for r in rows))
            result = subprocess.run([sys.executable, "-I", str(ROOT / "tools" / "remnant.py"), str(path)],
                                    capture_output=True, text=True, check=True)
            return json.loads(result.stdout)

    def test_fully_unbound_is_valid_report(self):
        report = self.run_checkpoint((-2.0, 2.0))
        self.assertEqual(report["bound_mass"], 0)
        self.assertEqual(report["unbound_fraction"], 1)
        self.assertEqual(report["unbound_mass"], 1)
        self.assertIsNone(report["remnant_r90"])
        self.assertIsNone(report["central_density"])
        self.assertIsNone(report["inner10pc_from_B"])
        self.assertIsNone(report["spin_J"])

    def test_bound_state_is_still_reported(self):
        report = self.run_checkpoint((0, 0))
        self.assertEqual(report["bound_mass"], 1)
        self.assertEqual(report["unbound_fraction"], 0)
        self.assertIsNotNone(report["remnant_r90"])

    def test_one_bound_particle_has_no_size_and_no_spin(self):
        report = self.report([(0, 0, 0, 0, 0, 0, 1, 1, 1, -1, 0.5, 0)])
        self.assertEqual((report["bound_mass"], report["remnant_r90"], report["spin_J"]), (1, 0, 0))
        self.assertIsNone(report["spin_J_over_sqrtGM3R90"])
        self.assertIsNone(report["equatorial_omega_over_kepler_0p7_to_1_r90"])

    def test_an_empty_shell_does_not_say_that_nothing_turns(self):
        report = self.report([(0, 0, 0, 0, -1, 0, 0, 1, 1, -5, 0.5, 0), (1, 0, 0, 0, 1, 0, 0, 1, 1, -2, 0.5, 1)])
        self.assertAlmostEqual(report["spin_J"], 0.5)
        self.assertEqual(report["remnant_r90"], 1)
        self.assertIsNone(report["equatorial_omega_over_kepler_0p7_to_1_r90"])

    def test_a_shell_on_circular_orbits_turns_at_break_up(self):
        # 1600 particles close to the centre and 400 round them, each at the speed of its own circular orbit, at any radius
        for scale in (0.5, 1.0, 1.6, 4.0):
            n, core = 2000, 1600
            rows = []
            for i in range(n):
                angle = i * math.pi * (3 - math.sqrt(5))
                r = scale * (1e-6 * i if i < core else 0.9 + 0.1 * (i - core) / (n - core))
                speed = math.sqrt(i / n / r) if i >= core else 0.0  # i particles of mass 1/n lie inside
                rows.append((r * math.cos(angle), r * math.sin(angle), 0, -speed * math.sin(angle), speed * math.cos(angle), 0,
                             0, 1, 1, -100 - (i == 0), 0.5, i % 2))
            report = self.report(rows)
            self.assertAlmostEqual(report["equatorial_omega_over_kepler_0p7_to_1_r90"], 1, delta=0.01, msg=f"at {scale}")


if __name__ == "__main__":
    unittest.main()
