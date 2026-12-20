import csv, os, subprocess, sys
import numpy as np
import pytest
from aa3reprocess.io import read_txt, read_chd
from aa3reprocess.correct import drift_factors, calibrate, reprocess

HERE = os.path.dirname(__file__); DATA = os.path.join(HERE, "..", "examples", "data")
TXT, CHD = os.path.join(DATA, "synthetic_run.TXT"), os.path.join(DATA, "synthetic_run.CHD")


def test_parser():
    cups = read_txt(TXT)
    assert len(cups) == 47
    assert [c.pk for c in cups if c.typ == "DRIF"] == [5, 27, 44]
    assert sum(c.typ == "CALB" for c in cups) == 5
    assert len(read_chd(CHD)) == 90 * 47 + 400


def test_drift_known_answer():
    f = drift_factors([1, 6, 30], [1, 11, 21], [100, 90, 80])
    assert f[0] == pytest.approx(1.0) and f[1] == pytest.approx(100 / 95) and f[2] == pytest.approx(100 / 80)


def test_drift_needs_two_cups():
    with pytest.raises(ValueError):
        drift_factors([1, 2], [1], [100])


def test_calibration_round_trip():
    x = np.array([0, 100, 200, 400]); s, b, r2 = calibrate(x, 3.0 * x + 50)
    assert s == pytest.approx(3.0) and b == pytest.approx(50.0) and r2 == pytest.approx(1.0)
    assert (650 - b) / s == pytest.approx(200.0)


def test_end_to_end_recovers_truth():
    R = reprocess(read_chd(CHD), read_txt(TXT))
    truth = {int(r["peak"]): float(r["true_conc"]) for r in csv.DictReader(open(os.path.join(DATA, "truth.csv")))}
    S = [r for r in R["rows"] if r["type"] in ("SAMP", "QUAL")]
    mae_raw = np.mean([abs(r["aace_result"] - truth[r["peak"]]) for r in S])
    mae_cor = np.mean([abs(r["conc_corrected"] - truth[r["peak"]]) for r in S])
    assert mae_cor <= 0.5 * mae_raw
    assert R["calibration"]["corrected"]["r2"] >= 0.999


def test_cli(tmp_path):
    subprocess.run([sys.executable, "-m", "aa3reprocess.cli", "run", "--txt", TXT, "--chd", CHD, "--out", str(tmp_path)],
                   check=True, cwd=os.path.join(HERE, ".."))
    for f in ("corrected_results.csv", "corrected_results.xlsx", "trace.png"):
        assert (tmp_path / f).exists()
