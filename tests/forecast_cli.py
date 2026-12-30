"""Exercise the forecast tools with synthetic chains and the archived joint state."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

main, build, replay, fixture = sys.argv[1:]
source = Path(__file__).resolve().parents[1]
archive = source / "future_datasets/sector_reference_v1"
state = archive / "reference_state.tsv"


def run(*args, error=None):
    result = subprocess.run(args, cwd=work, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=60)
    if error is None:
        assert result.returncode == 0, (args, result.stdout[-2000:])
    else:
        assert result.returncode != 0 and error in result.stdout, (args, result.stdout[-2000:])


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


with tempfile.TemporaryDirectory(prefix="gm-forecast-") as directory:
    work = Path(directory)
    for tail in ([], [""], ["--nRun", "2"]):
        run(main, "--forecast-file", *tail, error="--forecast-file requires a filename")
    for value in ("", "FutureA.dat"):
        run(main, "--forecast-file=" + value, error="--forecast-file requires a filename")
    run(main, "--forecast-file", "a", "--forecast-file", "b", error="may only be specified once")
    run(main, "--forecast-file", "FutureA.dat", error="requires full indSU3 PVD")
    run(main, "--indSU3", "--flagBJPSIP", "--flagBJPSIV", "--flagBDDb", "--pt-full-priors",
        "--pt-temperatures", "1,4", "--zero-subleading", "--forecast-file", "FutureA.dat",
        error="future fits must remain unrestricted")
    run(replay, state, "invalid", "--joint-state", "--cms-inputs", "unknown",
        error="--cms-inputs must be published or pas")

    # Pin the ordinary fit to the published Bd and Bs CMS inputs, independent of the fixture.
    run(replay, state, "published", "--joint-state")
    with (work / "published_measurements.tsv").open() as stream:
        cms = {row["observable"]: float(row["central"]) for row in csv.DictReader(stream, delimiter="\t")
               if row["block"] in ("corr:CS_Bdjpsik0s_CMS2026", "corr:CS_Bsjpsik0s_CMS2026")}
    assert cms == {"CBdjpsik0s": .011, "SBdjpsik0s": .711, "CBsjpsik0s": -.16, "SBsjpsik0s": -.06}, cms
    with (work / "published_precision.tsv").open() as stream:
        precision = {(row["row"], row["col"]): float(row["precision"])
                     for row in csv.DictReader(stream, delimiter="\t") if row["block"].endswith("_CMS2026")}
    # Only the statistical errors are correlated. Invert each 2x2 covariance analytically.
    for mode, var_c, var_s, cov in (
        ("Bdjpsik0s", .011**2 + .006**2, .013**2 + .009**2, .25 * .011 * .013),
        ("Bsjpsik0s", .21**2 + .01**2, .19**2 + .01**2, .04 * .21 * .19),
    ):
        c, s = "C" + mode, "S" + mode
        det = var_c * var_s - cov**2
        for i, j, numerator in ((c, c, var_s), (s, s, var_c), (c, s, -cov), (s, c, -cov)):
            assert math.isclose(precision[i, j], numerator / det, rel_tol=1e-12), (i, j)

    run(fixture, state)
    run(replay, "P.root", "wrong_cms", "--sectors", "P", error="Likelihood mismatch")
    run(replay, "oldD.root", "legacy", "--sectors", "D", "--allow-logl-mismatch", error="Prior mismatch")
    for sector in ("V", "D"):
        run(replay, sector + ".root", "wrong_ewp", "--sectors", sector,
            "--ewp", "0.10", error="Prior mismatch")

    run(build, "--ponly", "P.root", "--vonly", "V.root", "--donly", "D.root",
        "--replay", replay, "--cms-inputs", "pas", "--stride", "1", "--ewp", "0.03",
        "--candidate-file", source / "futureB_candidates_Dupdated.tsv", "--out", "generated")
    run(build, "--compare", archive, "generated")

    # A nonzero EWP prior must still produce exactly zero EWP in ideal truth.
    ideal = work / "ideal"
    run(build, "--pvd", "PVD.root", "--zero-subleading", "yes", "--ewp", ".03",
        "--replay", replay, "--cms-inputs", "pas", "--stride", "1",
        "--candidate-file", source / "futureB_candidates_Dupdated.tsv", "--out", ideal)
    assert {r["iteration"] for r in rows(ideal / "selected_samples.tsv")} == {"13"}
    params = {r["parameter"]: float(r["value"]) for r in rows(ideal / "reference_parameters.tsv")}
    pure = ("A1_", "A2_", "EA1_", "EA2_", "G1t_", "G2t_", "G3t_", "G4t_")
    for prefixes, count in ((pure, 120), (("dP",), 40)):
        fixed = {k: v for k, v in params.items() if k.startswith(prefixes)}
        assert len(fixed) == count and all(v == 0 for v in fixed.values()), fixed
    original = dict(line.split() for line in state.read_text().splitlines())
    for name, value in original.items():
        if not name.startswith(pure + ("dP",)):
            assert params[name] == float(value), name

    for prefix in ("PVD", "PVD_reference", "check_A_center", "check_B_center",
                   "check_A_shift", "check_B_shift"):
        for r in rows(ideal / (prefix + "_predictions.tsv")):
            assert all(math.isfinite(float(v)) for k, v in r.items() if k.startswith(("pred__", "obs__")))
            assert float(r["obs__BR_Bsjpsip0"]) == float(r["obs__BR_Bsjpsirho0"]) == 0.
            assert "obs__C_Bsjpsip0" not in r and "obs__f_0_Bsjpsirho0" not in r
            assert all(abs(float(v)) < 1e-12 for k, v in r.items() if k.startswith(("obs__C_", "obs__ACP_")))

    for scenario, size in (("A", 90), ("B", 127)):
        data = rows(ideal / ("Future" + scenario + ".tsv"))
        assert len(data) == size
        affected = [r for r in data if "Bsjpsip0" in r["observable"] or "Bsjpsirho0" in r["observable"]]
        assert len(affected) == 1 and affected[0]["observable"] == "BRBsjpsip0"
        assert affected[0]["origin"] == "retained_upper_limit_proxy"

    # Restoring only EWP must revive both modes in an unrestricted future fit.
    params.update({k: float(v) for k, v in original.items() if k.startswith("dP")})
    restored = work / "restored.tsv"
    restored.write_text("".join(f"{k}\t{v}\n" for k, v in params.items()))
    run(replay, restored, "bad_ideal", "--joint-state", "--zero-subleading",
        error="Joint parameter outside prior range: dP")
    run(replay, restored, "future", "--joint-state", "--check-future", ideal / "FutureB.dat")
    future = rows(work / "future_predictions.tsv")[0]
    assert float(future["obs__BR_Bsjpsip0"]) > 0 and float(future["obs__BR_Bsjpsirho0"]) > 0
    assert math.isfinite(float(future["log_likelihood_future"]))
