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

### obiwarp settings are fixed, not tuned by IPO (2026-12-01)

obiwarp runs with fixed settings: xcms's defaults, or per method in
`R/instrument_params.R` (`alignment$obiwarp`). IPO only tunes peak-density
grouping (`bw`, `binSize`), on QCs that are already aligned.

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
- **C, as a screen (2026-12-10):** `scripts/try_obiwarp.R` re-aligns a
  sample of ltQCs with xcms 4's `adjustRtime()` (the pipeline's own
  per-file call) at the corners of IPO's own obiwarp ranges (`gapInit`
  0-0.4, `gapExtend` 2.1-2.7, `binSize` 0.7-1, IPO's profStep) and against
  two other reference files, scored on retention-time agreement of anchor
  compounds across the QCs. A setting that passes goes into
  `alignment$obiwarp` by hand; settings stay fixed per method, not tuned
  per run.
- **Triggered by:** OPTIMA RP NEG (2026-12-10). `check_alignment.R` found
  obiwarp bending 150-210 s by about 3.5 s in roughly half the ltQCs
  (spread there 1.5 s before alignment, 5.3 s after; 20 compounds split
  into two features), while per-batch and per-file medians looked fine.
  `try_obiwarp.R` found no setting in IPO's ranges that fixes it: bends
  spread from -6 to +7 s and follow the batch (first batches one way, last
  the other); `gapInit` 0.4 and another reference only reduce it. Raw RTs
  already agreed within a peak width (1.2 s typical, 2.6 s for 90% of
  compounds), so the options are peakGroups or no alignment for RP NEG,
  screened by `try_peakgroups.R` before any pipeline change.
- **Revisit if** alignment looks poor on real data: a known compound or
  internal standard spreads in retention time across aligned QCs by more
  than about a peak width, or many files get `shift_flagged`.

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
- **Signal check** compares ltQC signal between batches, for the same reason,
  but judges the intensity cutoffs against sQCs too: they're pools of the
  study samples, while ltQCs can run more concentrated.
- **Unchanged, sQC first:** the IPO2 centWave subset (its score is per file,
  so the material doesn't need to match between files, and a batch pool is
  closest to the study samples), and the alignment reference (obiwarp aligns
  every file to one profile; a pool is the most representative one).
- **Unchanged:** the failed-injection check and the QC flags, which compare
  each file with its own batch.

### centWave intensity cutoffs are set per method, not tuned by IPO2 (2026-12-10)

IPO2 tunes `min_peakwidth`, `max_peakwidth`, `ppm` and `mzdiff`. `noise`,
`prefilter` and `snthresh` are fixed per method in `R/instrument_params.R`,
set from the noise floor that `scripts/check_signal.R` reports.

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
