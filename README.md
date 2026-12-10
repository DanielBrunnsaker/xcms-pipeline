# xcms-pipeline

Untargeted LC-MS preprocessing: mzML files in, one aligned feature table per
column × polarity (e.g. `RP_POS`) out. Steps per group: IPO2-tuned centWave
peak picking → failed-injection check → obiwarp alignment → IPO-tuned
peak-density correspondence → gap filling. Blank filtering, batch correction and
downstream statistics are not part of it.

Modeled after [MetaboComp/xcms_pipeline](https://github.com/MetaboComp/xcms_pipeline).

## Setup

Requires only Docker (WSL2 backend on Windows). On Linux, put `sudo` before
`docker build` unless you're in the `docker` group.

```
git clone https://github.com/DanielBrunnsaker/xcms-pipeline.git && cd xcms-pipeline
docker build --build-arg GIT_COMMIT=$(git describe --always --dirty) -t xcms-pipeline .
```

The base image is pinned by digest (Bioconductor 3.23, R 4.6.0), and package
versions come from `renv.lock`. `GIT_COMMIT` is written to every run's
`run_info` file; a `-dirty` suffix means you built from uncommitted changes.
**Rebuild after any code change**: the container doesn't see your checkout.

## Running

Run each step from the repo folder with `./run.sh <data-folder> <script>`.
The data folder holds one study's `.mzML` files (subfolders, e.g. per
batch, are fine); `metadata/` and `output/` are created inside it. Column,
polarity and batch come from the filenames, not the folders. `run.sh` uses
`sudo docker` when needed, and `metadata/` and `output/` end up owned by
you, not root.

### 1. Generate the sample sheet

```
./run.sh /path/to/data generate_sample_sheet.R
```

This writes `metadata/sample_sheet.xlsx` and parses batch, plate, column,
polarity, sample type (Sample / sQC / ltQC / Blank) and injection order from
the filenames. **Open it and review it:**

- Fill in `instrument`; it must match a key in `R/instrument_params.R`,
  e.g. `MRT`. `sample_group` and `notes` are optional.
- Check `sample_type`: only names starting with `sQC`, `ltQC` or `SolvBlank`
  are recognized; everything else becomes `Sample`. Allowed values are
  `Sample`, `sQC`, `ltQC` and `Blank`.
- Rows with `needs_review = TRUE` have filenames that couldn't be parsed
  (`parse_error` says why) and start with `include = FALSE`. Fill them in by
  hand and set `include = TRUE`, or leave them excluded.
- `include = FALSE` excludes any file without deleting the row.
- `batch` is what every per-batch step uses. `batch_plate` (e.g.
  `B5W17_Plate2`, or just the batch if there's no plate) isn't used by the
  pipeline; it's for plate-level batch correction downstream. Fill both in
  for `needs_review` rows.
- `sample_label` becomes the feature table's column name. It's unique by
  construction, e.g. `B9W21-sQC03`.

Steps 2 and 3 validate the sheet first and stop with a list of offending
rows if an included row has a blank required field, an unknown
`sample_type`, a missing file, or a duplicate `sample_label`. The sheet is
backed up before it's overwritten, so rerunning won't lose your edits.

### 2. Check QC injections

```
./run.sh /path/to/data check_qc_quality.R          # sQC + ltQC
./run.sh /path/to/data check_qc_quality.R false    # sQC only
```

This flags bad QC injections so IPO never tunes parameters on them. It writes
`qc_flagged`, `qc_peak_ratio` and `qc_flag_reason` into the sheet, plus
`metadata/qc_quality_report.html`. Flagged QCs are skipped for IPO, alignment
tuning and as the alignment reference. Flagging doesn't remove them from the
data: step 3 runs its own check on every file.

### 3. Run the pipeline

```
./run.sh /path/to/data run_peak_picking.R [ipo_scope] [ipo_subset_size] [ipo_fresh] [retgroup_qc_type] [center_sample] [injection_check]
```

A run takes hours. Over SSH, start it inside `tmux` so it survives a dropped
connection.

Arguments are positional, so to set one you must also give every argument
before it.

| Argument | Default | Options |
|---|---|---|
| `ipo_scope` | `global` | `global`: one centWave tuning per group. `batch`: one per batch. |
| `ipo_subset_size` | `4` | Number of QC files (or batches) IPO2 tunes on. |
| `ipo_fresh` | `false` | `true` ignores every cache and checkpoint and starts over. |
| `retgroup_qc_type` | `auto` | QC type used to tune peak grouping: `auto` (ltQC, else sQC), or prefer `sQC` or `ltQC`. ltQC first because it's the same material across the study; sQCs are pooled per batch. With fewer than 2 usable of both, the fixed `density` values in `R/instrument_params.R` are used. |
| `center_sample` | `qc` | Obiwarp reference: `qc` picks the non-flagged QC nearest the median injection order; `middle` uses xcms's positional default. |
| `injection_check` | `exclude` | `exclude` drops failed injections; `flag` keeps them (but never as the alignment reference); `stop` writes the check and stops before alignment. |

Example: per-batch tuning on 8 files, and stop after the injection check to
look at it first:

```
./run.sh /path/to/data run_peak_picking.R batch 8 false auto qc stop
```

Peak picking is cached, so rerunning afterwards with `exclude` continues
straight to alignment.

Parallel steps use all cores minus 2 by default, or at most
`XCMS_PIPELINE_CORES` (`XCMS_PIPELINE_CORES=8 ./run.sh ...`); set it on a
shared server.
Alignment uses at most 4 workers and gap filling at most 8, because each
worker holds a copy of the whole group.

Interrupted runs resume: IPO checkpoints mid-search, and picked peaks are
cached per group (or per batch). Caches are keyed on their inputs and
recompute on their own when files, QC flags or parameters change. If one
group fails, the others still run; the failures are listed at the end and
the script exits with an error.

## What to inspect

**After step 1:** the sheet. Check `needs_review` rows, `instrument`, and
that `injection_order` looks chronological within each batch.

**After step 2:** `qc_quality_report.html`, and the `qc_flag_reason` column
for every flagged QC.

**After step 3**, in this order:

1. **`output/<group>/sample_qc.csv`**: one row per file, combining every
   check. Sort by `notes`; every row with a note needs a look.
   - `injection_status = failed`: the file had under 25% (study sample) or
     35% (sQC/ltQC) of its batch's typical peak count. `injection_ratio`
     gives the exact fraction.
   - `alignment_status = excluded`: obiwarp couldn't align the file (reason
     in `notes`).
   - `shift_flagged = TRUE`: the alignment needed a retention-time shift more
     than 4× the batch's typical maximum. The file is kept, so check the
     alignment by eye.
   - `pct_filled`: share of the file's feature values that are gap-filled
     rather than detected. A file far above the others is suspect even if it
     passed everything else.
   - `in_feature_table = FALSE`: the file isn't in the feature table.
   - `median_peak_width_s`: median width of the file's picked peaks. Against
     injection order it should be roughly flat; a jump (e.g. a column
     replacement) means one global centWave setting may not fit both sides.
2. **`output/log_<timestamp>.txt`**: the full console log. Search for
   `WARNING`, especially these two:
   - "number of failed files changes with the threshold": failures don't
     form a clear group. Check `injection_check_sensitivity.csv` and the
     `ratio` column before trusting the exclusion.
   - "no QC anchor left": every QC of a type failed on a plate
     (`batch_plate`), so that plate has no QC of that type for downstream
     correction.
3. **`injection_check.csv` / `alignment_log.csv`**: the full detail behind
   `sample_qc.csv`, if you need it.
4. **`feature_table.csv`**: `n_detected` and `n_filled` per feature. A
   feature that is mostly filled is weakly supported.

## What to modify

| To change | Edit |
|---|---|
| Which files are used, their type, their instrument | The sample sheet (`include`, `sample_type`, `instrument`). No code changes needed. |
| centWave starting values and IPO2 search bounds per instrument/column/polarity | `R/instrument_params.R` |
| obiwarp settings (fixed, never tuned; xcms defaults otherwise), and grouping values for a group without enough QCs to tune them | `alignment` in `R/instrument_params.R` (see below) |
| Failed-injection rule (25% for study samples, 35% for QCs, 75th percentile, minimum 3 reference files) | Constants at the top of `R/injection_check.R` |
| Alignment shift flag (4×), alignment-failure stop (5%), correspondence `minFraction` (0.2) | Constants at the top of `R/peak_picking.R` |
| Core count | The `XCMS_PIPELINE_CORES` environment variable (caps every step) |

To fill in `alignment$density`, copy the tuned values from a good run of
the same method (one tuned on ltQC across many batches):

```
sudo docker run --rm -v /path/to/data:/data xcms-pipeline Rscript -e '
  dput(readRDS("/data/output/RP_POS/density_params.rds"))'
```

Until it's filled in, a group with fewer than 2 usable ltQC and fewer than 2
usable sQC stops after alignment. The other groups still run.

Every run records these settings in `run_info_<timestamp>.txt`. Changing a
threshold doesn't invalidate the peak-picking caches, so a rerun is cheap.

## Outputs

```
metadata/
  sample_sheet.xlsx                 the reviewed sheet (plus timestamped backups)
  qc_quality_report.html            step 2 report
output/
  log_<timestamp>.txt               full console log of the run
  run_info_<timestamp>.txt          commit, arguments, thresholds, package versions, sessionInfo
  sample_sheet_snapshot_<timestamp>.xlsx   the sheet exactly as used
  <column>_<polarity>/
    sample_qc.csv                   per-file summary of every check (start here)
    feature_table.csv               features × samples (+ n_detected, n_filled)
    feature_table_detected.csv      same layout: TRUE = detected, FALSE = gap-filled
    injection_check.csv             per-file peak count, batch reference, ratio, status
    injection_check_sensitivity.csv per sample type, failed files at 0.6-1.4x its threshold
    alignment_log.csv               per-file alignment status, median/max shift, shift flag
    peaks/peak_table.csv            every peak, including gap-filled ones
    peaks/xdata.rds                 the final XCMSnExp object
    ipo_params.rds, ipo_history.*   tuned centWave parameters (under <batch>/ in batch scope)
    batch_centwave_params.csv       batch scope: every batch's parameters side by side
    density_params.rds, density_history.*     tuned peak-density grouping parameters (bw, binSize); .csv: one row per IPO round
    picked_peaks.rds, *_key.rds     caches (safe to delete; they're recomputed)
```

Each group folder also gets a copy of the run_info file and the sheet snapshot.

## Methods notes

- **Failed injections**, per batch: the reference is the 75th percentile of
  peak count over study samples and sQCs. A study sample fails if it has
  fewer than 25% of that, an sQC or ltQC if it has fewer than 35%. QCs are
  the same material in every injection, so a healthy one sits near the
  reference (0.8-1.2 in OPTIMA RP_POS). The typical QC failure is an empty
  vial, at 10-27%, near blank level; QCs in a batch losing signal went down
  to 42% and are needed for drift correction, so 35% sits between. Study
  samples vary for real, so only outright failures are removed. ltQC is checked but doesn't set the reference (it's a different
  plasma). Blanks aren't checked. Because study samples set the reference, a
  batch where every QC failed is still caught, and if every file is healthy,
  nothing is removed. Suggested paper wording: *"Within each analytical
  batch, a reference peak count was defined as the 75th percentile of the
  peak counts of the study samples and sQCs. Study samples with fewer than
  25%, and QC injections (sQC and ltQC) with fewer than 35%, of this
  reference were considered failed injections and excluded prior to
  alignment."*
- **Alignment**: each file is obiwarp-aligned to one reference QC
  separately, with fixed obiwarp settings (xcms defaults unless set per
  method in `R/instrument_params.R`). obiwarp's cut at scan-time gaps is
  switched off: MRT files have a short lockmass gap every 30 s, the first
  right after scan 1, so with xcms's default only each file's first 0.1 s
  was aligned. obiwarp isn't tuned, because IPO can only tune it through
  older xcms code that always makes that cut. A file obiwarp can't align is
  excluded, but if more than 5% of a group's files fail, the run stops: that
  many points to a systematic problem, not bad files.
- **Grouping**: peak-density `bw` and `binSize` are tuned with IPO on the
  aligned ltQCs, up to 5 per batch. IPO's search starts at `bw` 0.5-2x the
  QC peaks' median width and `mzwid` 0.005-0.015 Da rather than its defaults
  for older HPLC methods (22-38 s, 0.015-0.035 Da). IPO's score assumes every file is the
  same sample: ltQC is the same material across the study, while sQCs are
  pooled per batch and differ between batches (used only as a fallback,
  never mixed with ltQC). Study samples are never used. A group with too few usable QCs gets fixed values previously
  tuned for the same method.
- **Blanks** go through alignment and gap filling but can't make a feature
  on their own: a feature must be present in ≥ 20% of the files of some
  non-blank sample type. Every feature still gets blank values for blank
  filtering later, and a `Blank` column: the number of blank files with a
  detected (not gap-filled) peak, like xcms's `Sample`/`sQC`/`ltQC` columns.

## Maintenance scripts

One-off diagnostics and migrations for output from older pipeline versions:
`fix_sample_labels.R`, `relabel_feature_table.R`, `check_file_health.R`,
`check_scan_gaps.R` (scan-time gaps in the QCs that
failed obiwarp in step 2; writes `metadata/scan_gap_check.txt`),
`check_signal.R` (noise floor per method, and signal and noise per batch,
from 2 ltQCs, 2 sQCs, a blank and a flagged QC per batch; writes
`metadata/signal_check.txt`; use it to set `noise`/`prefilter` in
`R/instrument_params.R` from the blanks' noise floor, and to see why a batch
has few detections or why its QCs were flagged),
`check_alignment.R` (after step 3, from its saved output: whether obiwarp
brings the same compound to the same RT across the ltQCs, with a verdict on
whether its settings need tuning, and whether the tuned grouping `bw` and
`binSize` merge or split features; writes `metadata/alignment_check.txt`),
`try_obiwarp.R` (when that verdict says obiwarp needs attention: which QC
files it mis-aligns and where, and a screen of obiwarp settings within IPO's
own ranges on a sample of ltQCs, with the setting to put in
`R/instrument_params.R`; writes `metadata/obiwarp_trials.txt`),
`try_peakgroups.R` (when no obiwarp setting fixes it: xcms's peakGroups
alignment and no alignment against the saved obiwarp alignment, from the
saved peaks only, fitted and scored on different compounds; writes
`metadata/peakgroups_trials.txt`).
Usage is in each file's header.

See `DEVELOPMENT.md` for running the tests.
