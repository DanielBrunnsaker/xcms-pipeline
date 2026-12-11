# Development

Notes for working on this repo — not needed just to run the pipeline (see
README.md for that).

## Tests

Unit tests cover the pure logic (filename parsing, sample sheet validation,
the failed-injection and QC rules, file selection, caches, the per-sample
summary) — not the parts that need real mzML files or a live Bioconductor run. No Docker required, just
`testthat`:
```
install.packages("testthat")   # one-time
Rscript tests/testthat.R
```
Also runs inside the image if you'd rather not install anything locally:
```
docker run --rm xcms-pipeline Rscript tests/testthat.R
```

Run them before any commit that touches `R/` — they're fast, and they exist
specifically to catch a logic slip before it costs a real (slow) Docker run.
A green test suite says nothing about whether the actual xcms/IPO2/IPO
integration works, though — only a real pipeline run confirms that.

## Design decisions

### Keep it slim: one-off diagnostics are deleted once answered (2026-12-10)

A diagnostic script written to answer one question is deleted once it's
answered; the answer goes in this file, and the code stays in git history.
Removed this way (all last in commit 8c3c02e): `try_obiwarp.R`,
`try_peakgroups.R` (alignment screens, below), `check_signal.R` (blank
noise floor, used to set the intensity cutoffs), `check_scan_gaps.R`
(obiwarp's scan-gap cut), `check_file_health.R`, and the label migrations
`fix_sample_labels.R` and `relabel_feature_table.R`. Also removed then,
as unused or duplicated: per-batch IPO tuning (`ipo_scope = batch`), the
`retgroup_qc_type` and `center_sample` options, step 2's second QC check
(obiwarp-aligned feature counts) and its HTML report, the injection
threshold-sensitivity table, and `peaks/peak_table.csv` (the same peaks are
in `xdata.rds`). `check_alignment.R` stays: it's run after every step 3.

### Failed injections are flagged, not removed (2026-12-11)

Step 3's `injection_check` defaults to `flag`: a failed injection stays in
the feature table, marked `injection_status = failed` in `sample_qc.csv`,
and is dropped downstream. It shapes nothing else: it's never a tuning QC
or the obiwarp reference, peakGroups adjusts it from its neighbours instead
of fitting it (and leaves it out of the 90% rule for alignment compounds),
and it gets an NA group in correspondence, like blanks (its peaks still
join features). So the other files come out as with `exclude`.

- **Why:** the decision can be made downstream with the feature data in
  hand, and changing it doesn't need a rerun.
- **Cost:** its columns hold gap-filled background values, which would pull
  drift correction down if not dropped first (README, "What to inspect").

### obiwarp settings are fixed, not tuned by IPO (2026-12-01)

obiwarp (`alignment=obiwarp`) runs with xcms's default settings. IPO only
tunes peak-density grouping (`bw`, `binSize`), on QCs that are already
aligned.

- **Why:** IPO tunes obiwarp through xcms's legacy `retcor.obiwarp()`, which
  always cuts each file at its first scan-time gap (> 5x the median scan
  interval, hard-coded). MRT files have a ~0.7 s lockmass gap every 30 s,
  the first right after scan 1, so every IPO trial aligned only the first
  0.1 s and the tuning had no effect. The pipeline's own obiwarp call
  (xcms 4 `adjustRtime()`) has the cut switched off
  (`rtimeDifferenceThreshold`, `OBIWARP_GAP_THRESHOLD`); IPO can't use it.
  Before commit 3c37b6c, the pipeline's own alignment was cut the same way,
  so earlier MRT runs were effectively not retention-time aligned.
- **Rejected, A:** patch legacy `retcor.obiwarp()` in every R process,
  including IPO's own worker processes (only possible via `.Rprofile`). A
  hidden patch of a package, fragile across xcms versions, and much slower
  tuning.
- **Screened instead (2026-12-10, `try_obiwarp.R`, since removed):**
  OPTIMA RP NEG ltQCs re-aligned with the pipeline's own per-file call at
  the corners of IPO's obiwarp ranges (`gapInit` 0-0.4, `gapExtend`
  2.1-2.7, `binSize` 0.7-1) and against two other reference files. The
  trigger: `check_alignment.R` found obiwarp bending 150-210 s by about
  3.5 s in roughly half the ltQCs (spread there 1.5 s before alignment,
  5.3 s after; 20 compounds split into two features), while per-batch and
  per-file medians looked fine. No setting fixed it: bends spread from -6
  to +7 s and follow the batch; `gapInit` 0.4 and another reference only
  reduce it. So peakGroups became the default (next entry).
- **Revisit if** alignment looks poor on real data: a known compound or
  internal standard spreads in retention time across aligned QCs by more
  than about a peak width, or many files get `shift_flagged`.

### RP is aligned with peakGroups, fitted per file (2026-12-10)

peakGroups is the default alignment; obiwarp is a run option
(`alignment=obiwarp`). peakGroups' settings are fixed
(`PEAKGROUPS_SETTINGS`, `R/alignment.R`), not tuned; IPO still tunes
grouping after alignment, as before.

- **How** (`align_peakgroups()`, `R/alignment.R`): a first
  peak-density grouping on the RTs before alignment, over the non-blank
  files (`bw` 2x the median peak width, to bridge the drift; `binSize`
  0.015 Da). Peak groups: peaks in at least 90% of those files, and at most
  10% of them with an extra peak (two compounds merged by the wide `bw` get
  excluded this way). Every non-blank file with peaks in at least half the
  groups gets its own loess fit (span 0.3); blanks and the rest are
  adjusted from the fitted files before and after them in injection order
  (xcms's subsetAdjust "average", handed the files in injection order).
- **Why:** a screen (`try_peakgroups.R`, since removed) on the saved
  peaks, scored on compounds not fitted on, over all ltQCs. RP NEG: fitted per file 0.54-0.57 s typical spread, 1.59-1.82 s
  for 90% of compounds, vs obiwarp 0.70 / 3.77 s, and no RT region made
  worse (obiwarp bends 150-210 s, previous entry). RP POS: 0.53-0.58 /
  1.21-1.32 s vs obiwarp 0.77 / 1.43 s. Fitted on the sQCs only, it barely
  beats no alignment (RP NEG 1.28 / 2.19 s vs 1.36 / 2.63 s): RT differences
  are per injection, so every file needs its own fit.
- **xcms's `extraPeaks`** is a count over all files (default 1). In
  thousands of files, a compound picked twice in two files would be
  excluded, so it's set as a share of the files (`extra_peaks_share`).
- **Rejected:** IPO's "loess" mode, which tunes peakGroups with grouping.
  It tunes on the ~150 tuning QCs, but its settings are counts of files
  (missing, extra peaks), and its first grouping uses the narrow tuned
  `bw`, which would miss files several seconds off before alignment.
- **Not yet verified:** whether the first grouping catches the RP POS B27
  files that were 4-6 s off before alignment. `check_alignment.R` on the
  rerun shows it (a still-offset batch).
- **HILIC:** the screen was inconclusive (32 anchors; none of the fit
  compounds in 90% of the files), most likely because 7 batches have m/z
  off (lockmass). Until that is fixed and HILIC is judged (step 3 with each
  alignment, then `check_alignment.R`), HILIC runs with `alignment=obiwarp`;
  the goal is one method for all.
- **Revisit if** `check_alignment.R` fails on a peakGroups run, many
  non-blank files are `adjusted` in `alignment_log.csv`, or xcms warns of
  overcorrection.

### IPO's grouping search starts from the data's peak width (2026-12-10)

IPO (`optimizeRetGroup()`) still tunes `bw` and `binSize`, unchanged except
where its search starts: `bw` at 0.5-2x the QC peaks' median width and
`mzwid` at 0.005-0.015 Da (`RETGROUP_BW_FACTORS`, `RETGROUP_MZWID` in
R/retgroup_optimization.R), instead of IPO's defaults (22-38 s,
0.015-0.035 Da). IPO moves the range on from there as usual.

- **Why:** on OPTIMA HILIC_POS (6-s peaks) IPO returned `bw` 22 s and
  `binSize` 0.015 Da, the lower corner of its default range, and
  `check_alignment.R` found 73% of features with a file contributing two
  peaks, a median 20 s apart (two compounds per feature). Its defaults are
  for older HPLC methods.
- **Rejected:** replacing IPO's search with our own grid search (prefer
  staying with the published method); fixed values per method.
- **Watch:** IPO stops at the first round that doesn't raise both its
  grouping score (GS) and RT score (RCS), and GS counts groups with a peak
  in every one of ~120 ltQCs. `density_history.csv` and `check_alignment.R`
  show each round; a returned round at the edge of its range, or many
  merged or split features in the check, means the search needs more than
  a better start.

### QC roles: ltQC across batches, sQC within a batch (2026-12-10)

ltQCs are the same material across the whole study; sQCs are pooled per
batch, so they differ between batches.

- **Grouping tuning** (`bw`, `binSize`) uses ltQC first, sQC only as a
  fallback: IPO's grouping score assumes every file is the same sample.
- **Unchanged, sQC first:** the IPO2 centWave subset (its score is per file,
  so the material doesn't need to match between files, and a batch pool is
  closest to the study samples), and the alignment reference (obiwarp aligns
  every file to one profile; a pool is the most representative one).
- **Unchanged:** the failed-injection check and the QC flags, which compare
  each file with its own batch.

### centWave intensity cutoffs are set per method, not tuned by IPO2 (2026-12-10)

IPO2 tunes `min_peakwidth`, `max_peakwidth`, `ppm` and `mzdiff`. `noise`,
`prefilter` and `snthresh` are fixed per method in `R/instrument_params.R`,
set from the blanks' noise floor (measured with `check_signal.R`, since
removed).

- **Why:** IPO's score (`IPO2:::calcPPS()`) rewards peaks with a 13C isotope
  and penalises peaks that should have one but don't. "Should" is judged
  against the mean of the weakest 3% of picked peaks, which moves when the
  intensity cutoffs move, so scores at different cutoffs aren't comparable.
  The score also doesn't measure what the cutoffs trade off (weak real
  peaks against noise peaks), and IPO2 tunes on pooled QCs from mostly
  normal batches, while the cutoffs cost most in low-sensitivity batches.
  Peaks lost at picking can't come back (gap filling only fills existing
  features); extra noise peaks are removed by later filters. So the cutoffs
  should err low.
- **Rejected:** adding them to IPO2's search (also 7 dimensions instead of 4
  for Nelder-Mead on a noisy, step-like objective).
- **Revisit if** a better-founded score for intensity cutoffs turns up.

## Known rough edges

- `IPO::optimizeRetGroup()` (peak-density grouping optimization, run with
  `retcorMethod = "none"` on already-aligned QCs) is a first integration of
  the legacy `IPO` package -- less battle-tested than the centWave (`IPO2`)
  side. Watch it closely on new data. IPO 1.38 rejects `"none"` in its own
  parameter check (a bug); `patch_ipo_retgroup_check()` wraps that one check.
- The grouping search doesn't checkpoint mid-run, unlike centWave's -- an
  interrupted run re-does it from scratch (the final result is cached to
  `density_params.rds` once it completes). Without alignment in each trial
  it's quick, so this matters less than it did. A safe
  round-boundary checkpoint is feasible (see `retGroupCalcExperimentsCluster`
  in the `IPO` package source) but not yet implemented -- deliberately held
  off since it'd only ever be a warm-start, not a true resume.
