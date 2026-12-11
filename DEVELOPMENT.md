# Development

Notes for working on the repo; README.md covers running it.

## Tests

Unit tests cover the pure logic (filename parsing, sheet validation, the
failed-injection and QC rules, file selection, caches, alignment and
feature-table helpers), not the xcms and IPO runs themselves. They need only
`testthat` (`install.packages("testthat")` once):
```
Rscript tests/testthat.R
```
or, inside the image, `docker run --rm xcms-pipeline Rscript tests/testthat.R`.
Run them before committing changes to `R/`. Only a real run confirms the
xcms and IPO integration.

## Design decisions

General first, then in pipeline order.

### Keep it slim (2026-12-10)

A diagnostic written to answer one question is deleted once answered; the
answer goes here and the code stays in git history. Removed this way (all
last in commit 8c3c02e): the alignment screens `try_obiwarp.R` and
`try_peakgroups.R`, `check_signal.R` (blank noise floor), `check_scan_gaps.R`,
`check_file_health.R`, and the label migrations `fix_sample_labels.R` and
`relabel_feature_table.R`. Removed at the same time as unused or duplicated:
per-batch IPO tuning, the `retgroup_qc_type` and `center_sample` options,
step 2's second QC check and its HTML report, the injection
threshold-sensitivity table, and `peaks/peak_table.csv`. `check_alignment.R`
stays: it's run after every step 3.

### centWave start values per method

IPO2 re-tunes from them on every run.

- **RP:** the mean of 3 IPO2 runs (batches B5W17, B6W18, B7W19);
  max_peakwidth varied from 15.8 to 36.4 s between them. Revisit with more
  batches.
- **HILIC:** from an IPO2 run on HILIC POS (min_peakwidth 4, max_peakwidth
  28, ppm 16.4). It hit the min_peakwidth upper bound (then 4) and nearly
  the ppm one (then 18), so both bounds were widened. min_peakwidth stops at
  6 s, the typical HILIC peak width (about 3.5 s on the 6-min RP gradient):
  a higher minimum would miss real peaks.

### centWave intensity cutoffs are fixed per method, not tuned (2026-12-10)

IPO2 tunes `min_peakwidth`, `max_peakwidth`, `ppm` and `mzdiff`. `noise`,
`prefilter` and `snthresh` are fixed per method in `R/instrument_params.R`,
from the blanks' noise floor.

- **Why:** IPO2's score (`IPO2:::calcPPS()`) rewards peaks with a 13C
  isotope and penalises peaks that should have one, judged against the
  weakest 3% of picked peaks. That reference moves with the cutoffs, so
  scores at different cutoffs aren't comparable, and the score doesn't
  measure the real trade-off (weak real peaks against noise peaks). IPO2
  also tunes on QCs from mostly normal batches, while the cutoffs cost most
  in weak batches. Peaks lost at picking can't come back; noise peaks are
  filtered later. So the cutoffs err low.
- **Values** (share of blank centroids below `noise` / above the prefilter
  intensity): RP POS 40% / 36%; RP NEG 39% / 36% (its background is about
  half of POS's); HILIC 19% / 72%. Rule: `noise` below the median blank
  centroid, prefilter intensity at most about 1.6x it.
- **Rejected:** adding them to IPO2's search (7 dimensions instead of 4 for
  Nelder-Mead on a noisy, step-like objective).
- **Revisit if** a better-founded score for intensity cutoffs turns up.

### Failed injections are flagged, not removed (2026-12-11)

Step 3's `injection_check` defaults to `flag`: a failed injection stays in
the feature table, marked `injection_status = failed` in `sample_qc.csv`,
and is dropped downstream. It shapes nothing else (README, Methods notes),
so the other files come out as with `exclude`.

- **Why:** the decision is made downstream, with the feature data in hand,
  and changing it needs no rerun.
- **Cost:** its columns hold gap-filled background values, which would pull
  drift correction down if not dropped first (README, "What to inspect").
- **Thresholds:** fixed fractions of the batch reference, not a z-score or
  MAD cut, so nothing is flagged when every file is healthy. In OPTIMA RP
  POS, healthy QCs sit at 0.8-1.2 of the reference; the typical QC failure,
  an empty vial, at 10-27%, near blank level; the lowest real QCs, in a
  batch losing signal, at 42%, and drift correction needs those. 35% sits
  between. The 75th percentile stays among healthy files unless over 75% of
  a batch failed, since failures only go low. Blanks aren't checked: early
  cleanup blanks carry atypical signal.

### obiwarp settings are fixed, not tuned by IPO (2026-12-01)

obiwarp (`alignment=obiwarp`) runs with xcms's defaults.

- **Why:** IPO tunes obiwarp through xcms's legacy `retcor.obiwarp()`,
  which cuts each file at its first scan-time gap (> 5x the median scan
  interval, hard-coded). MRT files have a ~0.7 s lockmass gap every 30 s,
  the first right after scan 1, so every IPO trial aligned only the first
  0.1 s. The pipeline's own call (xcms 4 `adjustRtime()`) switches the cut
  off (`OBIWARP_GAP_THRESHOLD`); IPO can't. Runs before commit 3c37b6c were
  cut the same way, so they were effectively not aligned.
- **Rejected:** patching `retcor.obiwarp()` in every R process, IPO's
  workers included (only possible via `.Rprofile`): hidden, fragile across
  xcms versions, and much slower tuning.
- **Per file, stopping above 5% failures** (`robust_adjust_rtime()`): a
  file obiwarp can't align is dropped instead of failing the group, at the
  cost of rebuilding the reference profile for each file. Before the gap cut
  was switched off, 80 QCs failed with "start_idx:end_idx: argument of
  length 0"; dropping them one by one hid the cause, hence the stop.
- **Screened (2026-12-10):** obiwarp bent 150-210 s by about 3.5 s in
  roughly half the RP NEG ltQCs (spread there 1.5 s before alignment, 5.3 s
  after; 20 compounds split in two), while per-batch medians looked fine.
  Neither the corners of IPO's obiwarp ranges (`gapInit` 0-0.4, `gapExtend`
  2.1-2.7, `binSize` 0.7-1) nor two other references fixed it: the bends
  run from -6 to +7 s and follow the batch. So peakGroups became the
  default (next entry).

### RP is aligned with peakGroups, fitted per file (2026-12-10)

peakGroups is the default, with fixed settings (`PEAKGROUPS_SETTINGS`); the
method is in README, Methods notes. obiwarp is a run option.

- **Why:** a screen on the saved peaks, scored on held-out compounds over
  all ltQCs (typical spread / spread of 90% of compounds): RP NEG
  0.54-0.57 / 1.59-1.82 s against obiwarp's 0.70 / 3.77 s, with no RT
  region made worse; RP POS 0.53-0.58 / 1.21-1.32 s against 0.77 / 1.43 s.
  Fitted on the sQCs only, it barely beat no alignment (RP NEG 1.28 / 2.19 s
  against 1.36 / 2.63 s): RT differences are per injection, so every file
  needs its own fit.
- **span 0.3** (top of IPO's 0.1-0.3) gave the tightest tail on held-out
  compounds in RP NEG; 0.1 bent files.
- **Extra peaks as a share:** xcms's `extraPeaks` is a count over all files
  (default 1), which in thousands of files excludes nearly every group. At
  most 10% of files with an extra peak also drops groups where the wide
  first `bw` merged two compounds.
- **Adjusted files** use xcms's subsetAdjust "average", with the files
  handed over in injection order.
- **Rejected:** IPO's "loess" mode, which tunes peakGroups along with
  grouping: its settings are counts of files (missing, extra peaks), and
  its first grouping uses the narrow tuned `bw`, which misses files several
  seconds off before alignment.
- **Not yet verified:** that peakGroups matches obiwarp on RP POS with the
  current code, including the B27 files that were 4-6 s off before
  alignment. Step 3 with each alignment, then `check_alignment.R`, decides.
- **HILIC:** the screen was inconclusive (32 anchors), most likely because 7
  batches have m/z off (lockmass). HILIC runs with `alignment=obiwarp` until
  that is fixed and it is judged the same way; the goal is one method for
  all.
- **Revisit if** `check_alignment.R` fails on a peakGroups run, many
  non-blank files are `adjusted` in `alignment_log.csv`, or xcms warns of
  overcorrection.

### IPO's grouping search starts from the data's peak width (2026-12-10)

IPO (`optimizeRetGroup()`) tunes `bw` and `binSize` as published, but starts
at `bw` 0.5-2x the QCs' median peak width and `mzwid` 0.005-0.015 Da
(`RETGROUP_BW_FACTORS`, `RETGROUP_MZWID`) instead of its defaults (22-38 s,
0.015-0.035 Da), which are for older HPLC methods.

- **Why:** on OPTIMA HILIC POS (6-s peaks) the defaults returned `bw` 22 s
  and `binSize` 0.015 Da, and `check_alignment.R` found 73% of features with
  a file contributing two peaks, a median 20 s apart.
- **Rejected:** our own grid search (staying with the published method);
  fixed values per method.
- **Watch:** IPO stops at the first round that doesn't raise both its
  grouping score and RT score. A returned round at the edge of its range
  (`density_history.csv`), or many merged or split features in
  `check_alignment.R`, means the search needs more than a better start.

### QC roles: ltQC across batches, sQC within a batch (2026-12-10)

ltQCs are the same material across the study; sQCs are pooled per batch and
differ between batches.

- **Grouping tuning** uses ltQC first, sQC only as a fallback: IPO's
  grouping score assumes every file is the same sample.
- **sQC first** for the IPO2 subset (its score is per file, and a batch pool
  is closest to the study samples) and for the obiwarp reference (the most
  representative single profile).

## Known rough edges

- **A batch that failed as a whole passes the injection check,** since each
  file is compared with its own batch. RP NEG B24 (about 380 peaks per
  sample, against thousands elsewhere) is excluded by hand
  (`include = FALSE`).
- **`IPO::optimizeRetGroup()`** is a first integration of the legacy `IPO`
  package, less tested here than IPO2. IPO 1.38 rejects
  `retcorMethod = "none"` in its own parameter check (a bug);
  `patch_ipo_retgroup_check()` wraps that one check.
- **The grouping search doesn't checkpoint mid-run;** an interrupted run
  redoes it (the result is cached once complete). A warm start at round
  boundaries would be possible (`retGroupCalcExperimentsCluster` in IPO) but
  isn't implemented.
