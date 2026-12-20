"""Write a synthetic AACE export pair (.TXT + .CHD) with known true concentrations.

The trace has a drifting baseline, a sensitivity that falls 10% over the run, a slow tail (carryover) behind every
peak, noise, and a few bubble spikes. Truth is written to truth.csv.
usage: python examples/make_synthetic_run.py [out_dir]
"""
import csv, os, sys
import numpy as np

SLOT, APEX = 90, 70            # seconds per cup; marker (apex) position after the cup's start
rng = np.random.default_rng(7)


def shape(t):
    """Unit peak: smooth rise to the apex at t=APEX, fast washout plus a slow 3% tail (the carryover)."""
    t = np.asarray(t, float); y = np.zeros_like(t)
    r = (t >= 0) & (t < APEX); y[r] = 0.5 * (1 - np.cos(np.pi * t[r] / APEX))
    f = t >= APEX; d = t[f] - APEX
    y[f] = 0.97 * np.exp(-(d / 18.0) ** 2) + 0.03 * np.exp(-d / 150.0)
    return y


def sequence():
    seq = [("Baseline", "BASL", None)] * 2 + [("Primer", "PRIM", 800.0), ("Baseline", "BASL", None)]
    seq += [("Drift", "DRIF", 400.0)]
    seq += [(f"Std {v:g}", "CALB", v) for v in (0, 100, 200, 400, 800)]
    seq += [("Baseline", "BASL", None)] * 3
    conc = [760, 15, 420, 30, 610, 55, 240, 12, 690, 80, 350, 25, 520, 40, 150, 700, 18, 300, 640, 22]
    for i, v in enumerate(conc[:10]):
        seq.append((f"S{i + 1:02d}", "SAMP", float(v)))
        if i == 3:
            seq += [("Baseline", "BASL", None)] * 3
    seq += [("Drift", "DRIF", 400.0), ("QC 400", "QUAL", 400.0), ("Baseline", "BASL", None), ("Baseline", "BASL", None)]
    for i, v in enumerate(conc[10:]):
        seq.append((f"S{i + 11:02d}", "SAMP", float(v)))
        if i == 4:
            seq += [("Baseline", "BASL", None)] * 3
    seq += [("Drift", "DRIF", 400.0), ("Baseline", "BASL", None), ("Baseline", "BASL", None), ("End", "END", None)]
    return seq


def main(out):
    os.makedirs(out, exist_ok=True)
    seq = sequence(); n = SLOT * len(seq) + 400; t = np.arange(1, n + 1)
    base = 2000 + 1.2 * t / 60 + 150 * np.sin(t / 1500.0)
    sens0 = 40.0                                         # AD per µg/L at the start
    y = base.copy(); rows = []
    for k, (sid, typ, v) in enumerate(seq):
        start = 1 + k * SLOT; pos = start + APEX
        if typ not in ("BASL", "END") and v:
            sens = sens0 * (1 - 0.10 * start / n)
            y += sens * v * shape(t - start)
        rows.append((sid, k + 1, k + 1, typ, v, start, pos))
    y += rng.normal(0, 25, n)
    for s in rng.choice(np.arange(500, n - 500), 4, replace=False):   # bubbles
        y[s:s + 3] += 6000
    y = np.round(y).astype(int)
    with open(os.path.join(out, "synthetic_run.CHD"), "w", encoding="latin1") as fh:
        for i in range(n):
            fh.write(f"{i + 1};{y[i]};\n")
    # an AACE-like result: baseline-subtracted apex height, calibrated once, no drift or carryover correction
    h = {r[1]: y[r[6] - 1] - base[r[6] - 1] for r in rows}
    cal = [(r[4], h[r[1]]) for r in rows if r[3] == "CALB"]
    m, b = np.polyfit([c[0] for c in cal], [c[1] for c in cal], 1)
    with open(os.path.join(out, "synthetic_run.TXT"), "w", encoding="latin1") as fh:
        fh.write('"Synthetic AACE-style export";\n\n')
        hdr = ["Sample ID", "Peak Number", "Cup Number", "Cup Type", "", "", "", "Time",
               "Std 1", "Results 1", "AD Values 1", "", "Start 1", "Marker 1", "Class 1", ""]
        fh.write(";".join(f'"{x}"' for x in hdr) + "\n")
        for sid, pk, cup, typ, v, start, pos in rows:
            res = "" if typ in ("BASL", "END") else f"{(h[pk] - b) / m:.3f}"
            ad = "" if typ in ("BASL", "END") else str(int(round(h[pk])))
            std = f"{v:g}" if typ == "CALB" else ""
            f = [sid, pk, cup, typ, "", "", "", "00:00:00", std, res, ad, "", start, pos, "", ""]
            fh.write(";".join(f'"{x}"' for x in f) + "\n")
    with open(os.path.join(out, "truth.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["peak", "sample_id", "type", "true_conc"])
        for sid, pk, cup, typ, v, start, pos in rows:
            if typ not in ("BASL", "END"):
                w.writerow([pk, sid, typ, v])
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "data"))
