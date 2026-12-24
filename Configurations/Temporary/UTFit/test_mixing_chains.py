"""Check the cold posterior of reduced Winter27 fits against the six Gaussian densities."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import uproot

from test_setup_mixing import COORDS, INPUT, SETUP, record


def reduced_fit(work, model, options):
    subprocess.run(["bash", SETUP, work, *options], check=True)
    # Keep only the mixing measurements and lattice weights. Freeze all other
    # inputs, including the individual members of correlated parameter groups.
    inputs = ["SM_parameters", "Flavour", "UTfit"]
    if model == "NPDF2":
        inputs.append(model)
    varied = {"CepsK"}
    observables = set()
    for coord, bag, obs in COORDS:
        varied.update((coord + "Th", bag))
        observables.update((bag, obs))
    lines = [model]
    for name in inputs:
        for line in (work / (name + ".conf")).read_text().splitlines():
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "ModelParameter":
                lines.append(line if fields[1] in varied else " ".join(fields[:3] + ["0.", "0."]))
            elif fields[0] == "ModelFlag" or (fields[0] == "Observable" and fields[1] in observables):
                lines.append(line)
    (work / "model.conf").write_text("\n".join(lines) + "\n")
    (work / "mc.conf").write_text("""NChains 2
PrerunMaxIter 1800
NIterationsPreRunFactorized 800
MultivariateProposal true
NIterationsUpdateMax 50
Iterations 500
Seed 9867
MCMCInitialPosition Center
WriteChain true
FindModeWithMinuit false
CalculateNormalization false
PrintAllMarginalized false
PrintCorrelationMatrix false
PrintKnowledgeUpdatePlots false
PrintParameterPlot false
PrintTrianglePlot false
""")


def run(analysis, work, option):
    result = subprocess.run([analysis, "model.conf", option], cwd=work, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    if result.returncode:
        raise RuntimeError(result.stdout)
    return result.stdout


def check(analysis, root):
    rows = [line.split() for line in INPUT.read_text().splitlines()]
    weights = {}
    for _, bag, obs in COORDS:
        weights[bag] = tuple(map(float, record(rows, "ModelParameter", bag)[2:4]))
        weights[obs] = tuple(map(float, record(rows, "Observable", obs)[8:10]))

    constants = {}
    for name, model, options in (("classic", "StandardModel", ["--classic"]),
                                 ("mixing", "StandardModel", []), ("signed", "NPDF2", ["--signed"])):
        work = root / name
        reduced_fit(work, model, options)
        if name == "classic":
            # Calibrate the three Q1 slopes using the ordinary observables.
            point = {}
            for line in run(analysis, work, "--noMC").splitlines():
                fields = line.split()
                if len(fields) == 3 and fields[1] == "=" and fields[0] in weights:
                    point[fields[0]] = float(fields[2])
            ds = point["Dms"] / point["BBs1"]
            dd = point["Dmd"] * point["BBsoBBd"] / point["BBs1"]
            dk = point["EpsilonK"] / point["BK1"]
        run(analysis, work, "mc.conf")
        with uproot.open(work / "MCout.root") as output:
            samples = output[model + "_mcmc"].arrays(library="np", how=dict)
        if name == "classic":
            bs, ratio, bk = (samples[k] for k in ("BBs1", "BBsoBBd", "BK1"))
            ms, md, eps = ds * bs, dd * bs / ratio, dk * bk
            jac = 0.
        else:
            ms, md, eps = (samples[k] for k in ("DMsTh", "DMdTh", "EpsilonKTh"))
            slope = dk * samples.get("CepsK", 1.)
            bs, ratio, bk = ms / ds, ms * dd / (md * ds), eps / slope
            jac = np.log(ratio / (md * ds * np.abs(slope)))
        values = dict(Dms=ms, Dmd=md, EpsilonK=eps, BBs1=bs, BBsoBBd=ratio, BK1=bk)
        expected = jac - .5 * sum(((values[k] - mean) / sigma) ** 2 for k, (mean, sigma) in weights.items())
        # All normalization constants are independent of the sampled point.
        residual = samples["LogProbability"] - expected
        assert len(residual) == 1000 and np.isfinite(residual).all()
        assert all(np.ptp(x) > 0. for x in values.values()), name + " did not move"
        np.testing.assert_allclose(residual, residual[0], atol=1.e-8, rtol=0.)
        print(name, "log posterior residual spread", np.ptp(residual))
        # Undo the normalized flat priors: each one shifts ln Z by minus the logarithm of its width.
        widths = 0.
        for line in (work / "model.conf").read_text().splitlines():
            fields = line.split()
            if fields[0] == "ModelParameter" and fields[1] in {"DMsTh", "DMdTh", "EpsilonKTh", "CepsK"}:
                if fields[3] == "flat_intervals":
                    widths += np.log(float(fields[5]) - float(fields[4]))
                elif float(fields[4]) > 0.:
                    widths += np.log(2. * float(fields[4]))
        constants[name] = residual[0] + widths
        np.testing.assert_allclose(constants[name], constants["classic"], atol=1.e-6, rtol=0.,
                                   err_msg=name + " prior normalization")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(args.analysis.resolve(), Path(tmp))
