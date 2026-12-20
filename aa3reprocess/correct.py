"""Baseline, carryover (tail) and drift correction, then recalibration.

Method
1. Spikes (bubbles) are masked: points far from a running median next to a sharp one-step jump.
2. Baseline: median of the trace just before each baseline cup's marker, linearly interpolated.
3. Peak height: median of the trace around each cup's marker, minus the baseline there.
4. Tail model: from isolated peaks (peaks not preceded by another peak within the tail length), fit
   tail(D) = alpha(D) * H + beta(D), where D is seconds after the apex and H the peak height.
5. Carryover: walking forward in time, each peak's height has the summed tails of all earlier (corrected) peaks
   subtracted.
6. Drift: factor = height(first drift cup) / height(drift cup), interpolated linearly in peak number between drift
   cups and held constant beyond them.
7. Calibration: linear fit of drift-corrected height vs nominal standard value over CALB cups; concentrations are
   (height - intercept) / slope.
"""
from __future__ import annotations
import numpy as np
from .io import Cup


def despike(y, thr=1500.0, win=15, pad=6):
    n = len(y)
    med = np.array([np.median(y[max(0, i - win):i + win + 1]) for i in range(n)])
    bad = np.abs(y - med) > thr
    jump = np.abs(np.diff(y, prepend=y[0])) > thr
    near = np.convolve(jump.astype(float), np.ones(2 * pad + 1), "same") > 0
    m = np.zeros(n, bool)
    for i in np.where(bad & near)[0]:
        m[max(0, i - pad):i + pad + 1] = True
    return ~m


def baseline_curve(y, cups: list[Cup], mask, win=10):
    """Baseline knots from baseline cups. A baseline cup read right after a peak still holds that peak's tail, so
    those are skipped when at least two other baseline cups remain."""
    use = [c for i, c in enumerate(cups) if c.is_baseline and (i == 0 or cups[i - 1].is_baseline)]
    if len(use) < 2:
        use = [c for c in cups if c.is_baseline]
    kx, ky = [], []
    for c in use:
        if True:
            lo = max(0, c.pos - 1 - win)
            seg, m = y[lo:c.pos], mask[lo:c.pos]
            if m.any():
                kx.append(c.pos); ky.append(float(np.median(seg[m])))
    if not kx:
        raise ValueError("no baseline cups (BASL/END) found")
    return np.interp(np.arange(1, len(y) + 1), kx, ky)


def apex(y, mask, pos, w=3):
    seg, m = y[pos - 1 - w:pos + w], mask[pos - 1 - w:pos + w]
    return float(np.median(seg[m])) if m.any() else float(y[pos - 1])


def peaks_of(cups):
    return [c for c in cups if not c.is_baseline]


def auto_isolated(cups: list[Cup]):
    """Peaks followed by at least two baseline cups, so their tails can be seen decaying with no later peak on top."""
    out = []
    for i, c in enumerate(cups):
        if not c.is_baseline and c.typ != "PRIM" and all(x.is_baseline for x in cups[i + 1:i + 3]) and len(cups[i + 1:i + 3]) == 2:
            out.append(c.pk)
    return out


def tail_model(y, cups, mask, base, isolated, lmax=620):
    """alpha(D), beta(D) for D = 0..lmax-1 seconds after the apex, from isolated peaks."""
    T, H = [], []
    starts = [c.start for c in peaks_of(cups)]
    for c in cups:
        if c.pk not in isolated or c.is_baseline:
            continue
        p = c.pos
        h = apex(y, mask, p) - base[p - 1]
        seg = (y[p - 1:p - 1 + lmax] - base[p - 1:p - 1 + lmax]).astype(float)
        seg = np.where(mask[p - 1:p - 1 + lmax], seg, np.nan)
        if len(seg) < lmax:
            seg = np.concatenate([seg, np.full(lmax - len(seg), np.nan)])
        nxt = [s for s in starts if s > p + 20]
        if nxt:
            cut = min(nxt) + 15 - p  # the next peak starts rising ~15 s after its start marker
            if cut < lmax:
                seg[max(cut, 0):] = np.nan
        T.append(seg); H.append(h)
    if len(T) < 2:
        raise ValueError("need at least 2 isolated peaks to fit the tail model")
    T, H = np.array(T), np.array(H)
    alpha, beta = np.full(lmax, np.nan), np.full(lmax, np.nan)
    for d in range(lmax):
        ok = ~np.isnan(T[:, d])
        if ok.sum() >= 3:
            A = np.column_stack([H[ok], np.ones(ok.sum())])
            alpha[d], beta[d] = np.linalg.lstsq(A, T[ok, d], rcond=None)[0]
        elif ok.sum() == 2:
            alpha[d], beta[d] = np.median(T[ok, d] / H[ok]), 0.0
    for d in range(1, lmax):  # tails decay: enforce monotone, non-negative
        if not np.isnan(alpha[d]) and not np.isnan(alpha[d - 1]):
            alpha[d] = max(0.0, min(alpha[d], alpha[d - 1])); beta[d] = max(0.0, min(beta[d], beta[d - 1]))
    have = np.where(~np.isnan(alpha))[0]
    last = have.max()
    for d in range(last + 1, lmax):  # extrapolate as exponential decay
        k = np.exp(-(d - last) / 80.0)
        alpha[d], beta[d] = alpha[last] * k, beta[last] * k
    alpha[np.isnan(alpha)] = 0.0; beta[np.isnan(beta)] = 0.0
    return alpha, beta


def carryover_correct(y, cups, mask, base, alpha, beta):
    lmax, prev, out = len(alpha), [], {}
    for c in peaks_of(cups):
        ex = apex(y, mask, c.pos) - base[c.pos - 1]
        carry = sum(alpha[c.pos - q] * hq + beta[c.pos - q] for q, hq in prev if 0 < c.pos - q < lmax)
        out[c.pk] = dict(height=ex, carry=carry, corrected=ex - carry)
        prev.append((c.pos, ex - carry))
    return out


def drift_factors(peak_numbers, drift_pk, drift_height):
    drift_pk, drift_height = np.asarray(drift_pk, float), np.asarray(drift_height, float)
    if len(drift_pk) < 2:
        raise ValueError("need at least 2 drift cups")
    return drift_height[0] / np.interp(np.asarray(peak_numbers, float), drift_pk, drift_height)


def calibrate(nominal, height):
    x, y = np.asarray(nominal, float), np.asarray(height, float)
    slope, intercept = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y - (slope * x + intercept)) ** 2) / np.sum((y - y.mean()) ** 2)
    return float(slope), float(intercept), float(r2)


def concentrations(cups, heights: dict):
    """Drift-correct and calibrate per-peak heights {pk: height}. Returns ({pk: conc}, info)."""
    pk = [c.pk for c in peaks_of(cups)]
    dr = [c for c in peaks_of(cups) if c.typ == "DRIF"]
    f = drift_factors(pk, [c.pk for c in dr], [heights[c.pk] for c in dr])
    hc = {p: heights[p] * fi for p, fi in zip(pk, f)}
    cal = [c for c in peaks_of(cups) if c.typ == "CALB" and c.nominal is not None]
    slope, intercept, r2 = calibrate([c.nominal for c in cal], [hc[c.pk] for c in cal])
    conc = {p: (hc[p] - intercept) / slope for p in pk}
    return conc, dict(slope=slope, intercept=intercept, r2=r2, drift=dict(zip(pk, f)))


def reprocess(y, cups, isolated=None, mask_windows=(), exclude_peaks=(), despike_threshold=1500.0):
    """Full pipeline. Returns per-cup records and QC info."""
    t = np.arange(1, len(y) + 1)
    mask = despike(y, despike_threshold)
    for a, b in mask_windows:
        mask &= ~((t >= a) & (t <= b))
    cups = [c for c in cups if c.pk not in set(exclude_peaks)]
    base = baseline_curve(y, cups, mask)
    iso = list(isolated) if isolated else auto_isolated(cups)
    alpha, beta = tail_model(y, cups, mask, base, iso)
    co = carryover_correct(y, cups, mask, base, alpha, beta)
    conc_base, info_base = concentrations(cups, {k: v["height"] for k, v in co.items()})
    conc_corr, info_corr = concentrations(cups, {k: v["corrected"] for k, v in co.items()})
    rows = []
    for c in peaks_of(cups):
        r = co[c.pk]
        rows.append(dict(peak=c.pk, cup=c.cup, type=c.typ, sample_id=c.id, nominal=c.nominal,
                         aace_result=c.result, height=r["height"], carryover=r["carry"],
                         height_corrected=r["corrected"], drift_factor=info_corr["drift"][c.pk],
                         conc_baseline_only=conc_base[c.pk], conc_corrected=conc_corr[c.pk]))
    return dict(rows=rows, baseline=base, mask=mask, alpha=alpha, beta=beta, isolated=iso,
                calibration=dict(baseline_only={k: info_base[k] for k in ("slope", "intercept", "r2")},
                                 corrected={k: info_corr[k] for k in ("slope", "intercept", "r2")}))
