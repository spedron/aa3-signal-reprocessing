# aa3-signal-reprocessing

Reprocesses SEAL AA3 segmented-flow analyzer runs from the raw 1-second detector trace when the instrument
software's own baseline, carryover, or drift correction fails.

On a segmented-flow analyzer each cup's peak rides on the decaying tail of the peaks before it (carryover), the
baseline wanders, and sensitivity drifts over a run. The AACE software corrects these from markers it places on the
trace, and when a run goes wrong (a misplaced baseline, cups run out of order, a sample run right after a baseline
cup) the reported results can be off in ways that break basic checks, such as total nitrogen coming out lower than
nitrate + nitrite. This package refits the corrections from the trace itself.

It was developed at a university water quality laboratory to rescue real runs; the repository ships only a
**synthetic** run so the method can be tested end to end against known true concentrations.

## Method
1. **Spikes** (bubbles) are masked: points far from a running median next to a sharp one-step jump.
2. **Baseline**: median of the trace before each baseline cup's marker, linearly interpolated. Baseline cups read
   directly after a peak still hold that peak's tail and are skipped when enough others remain.
3. **Peak height**: median of the trace around each cup's marker, minus the baseline there.
4. **Tail model**: from isolated peaks (peaks followed by baseline cups, so the tail can be seen decaying), fit
   `tail(D) = alpha(D) * H + beta(D)` for each second `D` after the apex; tails are forced to decay monotonically
   and extrapolated exponentially past the observed range.
5. **Carryover**: walking forward in time, the summed tails of all earlier (corrected) peaks are subtracted from
   each peak's height.
6. **Drift**: factor = height(first drift cup) / height(drift cup), interpolated linearly in peak number between
   drift cups and held constant beyond them.
7. **Calibration**: linear fit of corrected height vs. the standard values of the calibrant cups; concentration =
   (height − intercept) / slope.

## Install and quick start
```bash
python -m venv .venv && .venv/bin/pip install -e ".[test]"
.venv/bin/pytest -q
.venv/bin/aa3reprocess run --txt examples/data/synthetic_run.TXT --chd examples/data/synthetic_run.CHD \
    --config examples/example_config.json --out out
```
Outputs in `out/`: `corrected_results.csv`, `corrected_results.xlsx` (a *Corrected* sheet with original and
corrected values per cup, and a *QC* sheet with calibration, drift cups, QC recoveries, and the peaks used for the
tail model), and `trace.png` (trace, fitted baseline, masked spikes, and the fitted tail).

On the synthetic run, the mean absolute error on samples and QC cups falls from 12.7 µg/L (single calibration, no
drift or carryover correction) to 2.8 µg/L after reprocessing. Regenerate the data with
`python examples/make_synthetic_run.py`.

## Input files
Export both from AACE for the run:
- **.TXT results table**: latin-1, `;`-separated, quoted; the table starts at the row whose first field is
  `Sample ID`. Fields 0–3 are Sample ID, Peak Number, Cup Number, Cup Type (`BASL`, `PRIM`, `DRIF`, `CALB`, `SAMP`,
  `QUAL`, `END`). Each channel has 8 fields starting at `8 + 8 × (channel − 1)`: standard value, result, AD
  (peak height), –, peak start (s), peak marker (s), class, –. Check your export's columns against this layout.
- **.CHD trace**: `;`-separated integers, one row per second; column `channel` holds that channel's signal.

## Config (`--config`, all optional)
| field | meaning |
|---|---|
| `isolated_peaks` | peak numbers to fit the tail model from; `null` picks peaks followed by two baseline cups |
| `mask_windows` | `[[start_s, end_s], ...]` stretches of trace to ignore (e.g. a pump hiccup) |
| `exclude_peaks` | peak numbers to drop entirely (e.g. a cup known to be bad) |
| `despike_threshold` | AD jump treated as a bubble spike (default 1500) |

## Limitations
- The tail model assumes peak shape does not change across the run; a changed flow rate or reagent mid-run breaks it.
- Corrections for samples near the detection limit are model-dependent, because low standards themselves sit on tails.
- Results should be checked against independent QC (check standards, duplicates, TN ≥ NO3+NO2) before reporting.

## License
MIT
