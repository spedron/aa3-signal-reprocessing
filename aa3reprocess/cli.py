"""Command line: aa3reprocess run --txt RUN.TXT --chd RUN.CHD [--channel 1] [--config cfg.json] --out DIR"""
from __future__ import annotations
import argparse, csv, json, os
import numpy as np
from .io import read_txt, read_chd
from .correct import reprocess

COLS = ["peak", "cup", "type", "sample_id", "nominal", "aace_result", "height", "carryover", "height_corrected",
        "drift_factor", "conc_baseline_only", "conc_corrected"]


def write_xlsx(path, R):
    from openpyxl import Workbook
    from openpyxl.styles import Font
    wb = Workbook(); ws = wb.active; ws.title = "Corrected"
    ws.append(COLS)
    for c in ws[1]:
        c.font = Font(bold=True)
    for r in R["rows"]:
        ws.append([r[k] for k in COLS])
    qc = wb.create_sheet("QC")
    qc.append(["Calibration", "slope", "intercept", "R2"])
    for k in ("baseline_only", "corrected"):
        c = R["calibration"][k]; qc.append([k, c["slope"], c["intercept"], c["r2"]])
    qc.append([]); qc.append(["Drift cups", "peak", "AACE result", "corrected"])
    for r in R["rows"]:
        if r["type"] == "DRIF":
            qc.append(["", r["peak"], r["aace_result"], r["conc_corrected"]])
    qc.append([]); qc.append(["QC cups", "sample", "nominal", "AACE recovery %", "corrected recovery %"])
    for r in R["rows"]:
        if r["type"] == "QUAL" and r["nominal"]:
            a = 100 * r["aace_result"] / r["nominal"] if r["aace_result"] is not None else None
            qc.append(["", r["sample_id"], r["nominal"], a, 100 * r["conc_corrected"] / r["nominal"]])
    qc.append([]); qc.append(["Isolated peaks used for the tail model", ", ".join(map(str, R["isolated"]))])
    wb.save(path)


def write_png(path, y, R, cups):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = np.arange(1, len(y) + 1)
    fig, ax = plt.subplots(2, 1, figsize=(11, 6), gridspec_kw=dict(height_ratios=[2, 1]))
    ax[0].plot(t, y, lw=0.6, color="0.3", label="detector trace")
    ax[0].plot(t, R["baseline"], color="tab:blue", label="fitted baseline")
    ax[0].plot(t[~R["mask"]], y[~R["mask"]], ".", ms=2, color="tab:red", label="masked (spikes)")
    ax[0].set_ylabel("AD"); ax[0].legend(loc="upper right", fontsize=8)
    d = np.arange(len(R["alpha"]))
    ax[1].plot(d, 100 * R["alpha"], color="tab:orange")
    ax[1].set_xlabel("seconds after apex"); ax[1].set_ylabel("tail, % of peak")
    fig.tight_layout(); fig.savefig(path, dpi=120); plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="aa3reprocess")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="reprocess one channel of one run")
    r.add_argument("--txt", required=True); r.add_argument("--chd", required=True)
    r.add_argument("--channel", type=int, default=1); r.add_argument("--config")
    r.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = json.load(open(a.config)) if a.config else {}
    cups = read_txt(a.txt, a.channel); y = read_chd(a.chd, a.channel)
    R = reprocess(y, cups, isolated=cfg.get("isolated_peaks"), mask_windows=cfg.get("mask_windows", []),
                  exclude_peaks=cfg.get("exclude_peaks", []), despike_threshold=cfg.get("despike_threshold", 1500.0))
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "corrected_results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS); w.writeheader(); w.writerows(R["rows"])
    write_xlsx(os.path.join(a.out, "corrected_results.xlsx"), R)
    write_png(os.path.join(a.out, "trace.png"), y, R, cups)
    c = R["calibration"]["corrected"]
    print(f"{len(R['rows'])} cups; calibration slope {c['slope']:.3f}, intercept {c['intercept']:.1f}, R2 {c['r2']:.5f}")
    print("isolated peaks for the tail model:", R["isolated"])
    print("wrote", a.out)


if __name__ == "__main__":
    main()
