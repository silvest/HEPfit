"""Run with python3 test_setup_cmfv.py from a HEPfit source checkout."""

import subprocess
import tempfile
import unittest
from pathlib import Path


SETUP = Path(__file__).resolve().with_name("setup_cmfv.sh")


class RangeTest(unittest.TestCase):
    def run_setup(self, *args, valid=True):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            result = subprocess.run(["bash", SETUP, out, *args], cwd=tmp,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if not valid:
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertFalse(out.exists(), "Invalid options must fail before setup")
                return
            self.assertEqual(result.returncode, 0, result.stdout)
            lines = (out / "CMFV.conf").read_text().splitlines()
            return {t[1]: tuple(map(float, t[2:5])) for t in map(str.split, lines)
                    if t and t[0] == "ModelParameter"}

    def check_range(self, params, name, lo, hi):
        centre, gaussian, half = params[name]
        self.assertEqual(gaussian, 0.)
        self.assertAlmostEqual(centre - half, lo, delta=1e-14)
        self.assertAlmostEqual(centre + half, hi, delta=1e-14)

    def test_multiple_shifts(self):
        params = self.run_setup("--range", "CMFV_dX", "-1.2378549:-1.2378548",
                                "--range", "CMFV_dY", "-3:-0.95", "--range", "Ftt", "-1e0:2")
        self.check_range(params, "CMFV_dX", -1.2378549, -1.2378548)
        self.check_range(params, "CMFV_dY", -3., -.95)
        self.check_range(params, "Ftt", -1., 2.)
        self.assertEqual(params["CMFV_r_bsll"], (1., .067, 0.))

    def test_ranges_override_presets(self):
        params = self.run_setup("--range", "CMFV_dX", "-.5:1", "--zdom", "--smlike",
                                "--range", "CMFV_dE", "-4:2", "--dE", "-30:30")
        self.check_range(params, "CMFV_dX", -.5, 1.)
        self.check_range(params, "CMFV_dE", -4., 2.)
        self.check_range(params, "CMFV_dC7", -.6, .5)
        for name in ("CMFV_dY", "CMFV_dZ"):
            self.assertEqual(params[name], (0., 0., 0.))

    def test_invalid_ranges(self):
        for bounds in ("1.2.3:..", "1:", ":1", "1:2:3", "2:1", "1:1", "nan:1", "0:1e999",
                       "1:1.0000000000000002"):
            with self.subTest(bounds=bounds):
                self.run_setup("--range", "Ftt", bounds, valid=False)
        self.run_setup("--range", "Ftt", valid=False)
        self.run_setup("--range", "Ftt", "-1:2", "--range", "CMFV_dX", "2:1", valid=False)

    def test_fixed_penguin(self):
        params = self.run_setup("--dE", "0:0")
        self.assertEqual(params["CMFV_dE"], (0., 0., 0.))
        self.run_setup("--dE", "0:0", "--range", "CMFV_dE", "-1:1", valid=False)

    def test_invalid_shifts(self):
        for name in ("CMFV_d.", "CMFV_r_bsll", "CMFV_muNP", "CMFV_dE", "unknown"):
            with self.subTest(name=name):
                self.run_setup("--range", name, "0:1", valid=False)
        self.run_setup("--range", "CMFV_dY", "0:1", "--zdom", valid=False)
        self.run_setup("--zdom", "--range", "CMFV_dZ", "0:1", valid=False)
        self.run_setup("--range", "Ftt", "0:1", "--sm", valid=False)


if __name__ == "__main__":
    unittest.main()
