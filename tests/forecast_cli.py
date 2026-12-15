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


with tempfile.TemporaryDirectory(prefix="gm-forecast-") as directory:
    work = Path(directory)
    for tail in ([], [""], ["--nRun", "2"]):
        run(main, "--forecast-file", *tail, error="--forecast-file requires a filename")
    for value in ("", "FutureA.dat"):
        run(main, "--forecast-file=" + value, error="--forecast-file requires a filename")
    run(main, "--forecast-file", "a", "--forecast-file", "b", error="may only be specified once")
    run(main, "--forecast-file", "FutureA.dat", error="requires full indSU3 PVD")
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
