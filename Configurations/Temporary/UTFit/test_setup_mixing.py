"""Generate Winter27 and CMFV run directories without a HEPfit build."""

import itertools
from pathlib import Path
import subprocess
import tempfile
import unittest


HERE = Path(__file__).resolve().parent
SETUP = HERE / "setup_mixing.sh"
CMFV = HERE.parent / "CMFV" / "setup_cmfv.sh"
INPUT = HERE / "Winter27" / "Current" / "UTfit.conf"
COORDS = (("DMs", "BBs1", "Dms"), ("DMd", "BBsoBBd", "Dmd"), ("EpsilonK", "BK1", "EpsilonK"))


def record(lines, entry, name):
    matches = [r for r in lines if r[:2] == [entry, name]]
    assert len(matches) == 1, (entry, name, matches)
    return matches[0]


class MixingSetup(unittest.TestCase):
    def generate(self, options, cmfv=False):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "test fit"
            result = subprocess.run(["bash", CMFV if cmfv else SETUP, out, *options], cwd=tmp,
                                    check=True, stdout=subprocess.PIPE, text=True)
            text = (out / "UTfit.conf").read_text()
            if cmfv:
                text += (out / "CMFV.conf").read_text()
            else:
                mass = any(name + "Parametrization true" in text for name in ("DMs", "DMd"))
                self.assertEqual("--signed" in result.stdout, mass and "--signed" not in options)
                np = (out / "NPDF2.conf").read_text()
                if "EpsilonKParametrization true" in text:
                    rows = [line.split() for line in np.splitlines()]
                    self.assertEqual(record(rows, "ModelParameter", "CepsK")[2:],
                                     ["1.", "flat_intervals", "-2.", "2."])
                else:
                    self.assertEqual(np, INPUT.with_name("NPDF2.conf").read_text())
            return text

    def check_inputs(self, text, enabled, signed=False, cmfv=False):
        original = [line.split() for line in INPUT.read_text().splitlines()]
        generated = [line.split() for line in text.splitlines()]
        for name, bag, obs in COORDS:
            source = record(original, "ModelParameter", bag)
            fixed = record(generated, "ModelParameter", bag)
            measured = record(original, "Observable", obs)
            self.assertEqual(record(generated, "Observable", obs), measured)
            weighted = record(generated, "Observable", bag)
            if name not in enabled:
                self.assertEqual(fixed, source)
                self.assertEqual(weighted, record(original, "Observable", bag))
                self.assertFalse(any(row[1:2] == [name + "Th"] for row in generated))
                continue
            self.assertEqual(fixed[2], source[2])
            self.assertEqual(list(map(float, fixed[3:])), [0., 0.])
            self.assertEqual(weighted[6:], ["MCMC", "weight", *source[2:]])
            mass = name != "EpsilonK"
            prefix = "CMFV_" + name if cmfv and mass else name
            self.assertEqual(record(generated, "ModelFlag", prefix + "Parametrization")[2], "true")
            prior = record(generated, "ModelParameter", prefix + "Th")
            center, half = float(measured[8]), 50 * float(measured[9])
            self.assertEqual(float(prior[2]), center)
            if signed and mass:
                self.assertEqual(prior[3], "flat_intervals")
                self.assertAlmostEqual(float(prior[4]), -center - half)
                self.assertAlmostEqual(float(prior[5]), center + half)
            else:
                self.assertEqual(float(prior[3]), 0.)
                self.assertAlmostEqual(float(prior[4]), half)

    def test_subsets(self):
        names = [name for name, _, _ in COORDS]
        self.assertEqual(self.generate(["--classic"]), INPUT.read_text())
        self.check_inputs(self.generate([]), names)
        for size in (1, 2, 3):
            for subset in itertools.combinations(names, size):
                with self.subTest(subset=subset):
                    options = ["--" + name.lower() + "-param" for name in subset]
                    self.check_inputs(self.generate(options), subset)
        self.check_inputs(self.generate(["--signed"]), names, signed=True)

    def test_cmfv(self):
        self.check_inputs(self.generate(["--epsilonk-param"], True), ["EpsilonK"], cmfv=True)
        options = ["--dms-param", "--dmd-param", "--epsilonk-param", "--fix-irrelevant"]
        self.check_inputs(self.generate(options, True), ["DMs", "DMd", "EpsilonK"], cmfv=True)

    def test_cmfv_sm(self):
        text = self.generate(["--sm", "--dms-param", "--dmd-param", "--epsilonk-param"], True)
        self.check_inputs(text, ["DMs", "DMd", "EpsilonK"], cmfv=True)
        rows = [line.split() for line in text.splitlines()]
        self.assertEqual(list(map(float, record(rows, "ModelParameter", "Ftt")[2:])), [0., 0., 0.])

    def test_invalid_options(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            for args in (["--classic", "--dms-param"], ["--epsilonk-param", "--signed"], ["--typo"]):
                result = subprocess.run(["bash", SETUP, out, *args], stderr=subprocess.PIPE)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
