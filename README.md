# xcms-pipeline

Untargeted LC-MS preprocessing: mzML files in, one aligned feature table per
column × polarity (e.g. `RP_POS`) out. Steps per group: IPO2-tuned centWave
peak picking → failed-injection check → retention-time alignment (peakGroups,
or obiwarp on request) → IPO-tuned peak-density correspondence → gap
filling. Blank filtering, batch correction and downstream statistics are not
part of it.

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
./run.sh /path/to/data check_qc_quality.R
```

This flags failed sQC and ltQC injections (the failed-injection rule below,
on peaks picked with the method's starting centWave values) so IPO never
tunes on them. It writes `qc_flagged`, `qc_peak_ratio` and `qc_flag_reason`
into the sheet. Flagged QCs are skipped for IPO's tuning (centWave and
grouping) and as the obiwarp reference; they stay in the data, since step 3
runs its own check on every file.

### 3. Run the pipeline

```
./run.sh /path/to/data run_peak_picking.R [key=value ...]
```

| Argument | Default | Options |
|---|---|---|
| `alignment` | `peakgroups` | `obiwarp`: align each file to one reference QC with obiwarp instead (see Methods notes). |
| `ipo_subset_size` | `8` | Number of QC files IPO2 tunes centWave on. |
| `fresh` | `false` | `true` ignores every cache and checkpoint and starts over. |
| `injection_check` | `flag` | `flag` keeps failed injections in the feature table, marked in `sample_qc.csv`, without letting them shape anything else (see Methods notes); `exclude` drops them; `stop` writes the check and stops before alignment. |

Example: align with obiwarp, and stop after the injection check to look at
it first:

```
./run.sh /path/to/data run_peak_picking.R alignment=obiwarp injection_check=stop
```

A run takes hours. Over SSH, start it inside `tmux` so it survives a dropped
connection.

Parallel steps use all cores minus 2 by default, or at most
`XCMS_PIPELINE_CORES` (`XCMS_PIPELINE_CORES=8 ./run.sh ...`); set it on a
shared server. obiwarp uses at most 4 workers and gap filling at most 8,
because each worker holds a copy of the whole group.

Interrupted runs resume: IPO checkpoints mid-search, and picked peaks are
cached per group. Caches are keyed on their inputs and recompute on their
own when files, QC flags or parameters change, so a rerun with another
`alignment` starts at alignment. If one group fails, the others still run;
the failures are listed at the end and the script exits with an error.

### 4. Check alignment and grouping

```
./run.sh /path/to/data check_alignment.R
```

From step 3's saved output: whether alignment brings the same compound to
the same retention time across the ltQCs, with a verdict, and whether the
tuned grouping `bw` and `binSize` merge or split features. Writes
`metadata/alignment_check.txt`; how to read it is at its end.

## What to inspect

**After step 1:** the sheet. Check `needs_review` rows, `instrument`, and
that `injection_order` looks chronological within each batch.

**After step 2:** the `qc_flag_reason` column for every flagged QC.

**After step 3**, in this order:

1. **`output/<group>/sample_qc.csv`**: one row per file, combining every
   check. Sort by `notes`; every row with a note needs a look.
   - `injection_status = failed`: the file had under 25% (study sample) or
     35% (sQC/ltQC) of its batch's typical peak count. `injection_ratio`
     gives the exact fraction. With `flag` (the default) it's still in the
     feature table, with gap-filled background values: **drop these columns
     before any downstream step**, drift correction above all:
     ```r
     qc <- read.csv("sample_qc.csv")
     ft <- read.csv("feature_table.csv", check.names = FALSE)
     ft <- ft[, !names(ft) %in% qc$sample_label[qc$injection_status %in% "failed"]]
     ```
   - `alignment_status = adjusted` (peakGroups): the file wasn't fitted on
     its own but adjusted from the fitted files before and after it. Normal
     for blanks; a study sample or QC with it (note "few alignment
     compounds") had peaks in under half the compounds alignment uses.
   - `alignment_status = excluded` (obiwarp): obiwarp couldn't align the
     file (reason in `notes`).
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
   `WARNING`, especially "no QC anchor left": every QC of a type failed on a
   plate (`batch_plate`), so that plate has no QC of that type for
   downstream correction.
3. **`metadata/alignment_check.txt`** (step 4).
4. **`feature_table.csv`**: `n_detected` and `n_filled` per feature. A
   feature that is mostly filled is weakly supported.

## What to modify

| To change | Edit |
|---|---|
| Which files are used, their type, their instrument | The sample sheet (`include`, `sample_type`, `instrument`). No code changes needed. |
| centWave starting values and IPO2 search bounds per instrument/column/polarity, and grouping values for a group without enough QCs to tune them (`density`, see below) | `R/instrument_params.R` |
| Failed-injection rule (25% for study samples, 35% for QCs, 75th percentile, minimum 3 reference files) | Constants at the top of `R/injection_check.R` |
| peakGroups settings, alignment shift flag (4×), obiwarp-failure stop (5%) | Constants at the top of `R/alignment.R` |
| Correspondence `minFraction` (0.2) | `R/correspondence.R` |
| Core count | The `XCMS_PIPELINE_CORES` environment variable (caps every step) |

To fill in `density`, copy the tuned values from a good run of the same
method (one tuned on ltQC across many batches):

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
  alignment_check*.txt/.csv         step 4
output/
  log_<timestamp>.txt               full console log of the run
  run_info_<timestamp>.txt          commit, arguments, thresholds, package versions, sessionInfo
  sample_sheet_snapshot_<timestamp>.xlsx   the sheet exactly as used
  <column>_<polarity>/
    sample_qc.csv                   per-file summary of every check (start here)
    feature_table.csv               features × samples (+ n_detected, n_filled)
    feature_table_detected.csv      same layout: TRUE = detected, FALSE = gap-filled
    injection_check.csv             per-file peak count, batch reference, ratio, status
    alignment_log.csv               per-file alignment method, status, median/max shift, shift flag
    peaks/xdata.rds                 the final XCMSnExp object: every peak, aligned RTs, features
    ipo_params.rds, ipo_history.*   tuned centWave parameters
    density_params.rds, density_history.*     tuned peak-density grouping parameters (bw, binSize); .csv: one row per IPO round
    picked_peaks.rds, *_key.rds     caches (safe to delete; they're recomputed)
```

Each group folder also gets a copy of the run_info file and the sheet
snapshot. Every peak as a table:
`as.data.frame(xcms::chromPeaks(readRDS("peaks/xdata.rds")))`.

## Methods notes

- **Failed injections**, per batch: the reference is the 75th percentile of
  peak count over study samples and sQCs. A study sample fails if it has
  fewer than 25% of that, an sQC or ltQC if it has fewer than 35%. QCs are
  the same material in every injection, so a healthy one sits near the
  reference (0.8-1.2 in OPTIMA RP_POS). The typical QC failure is an empty
  vial, at 10-27%, near blank level; QCs in a batch losing signal went down
  to 42% and are needed for drift correction, so 35% sits between. Study
  samples vary for real, so only outright failures are flagged. ltQC is
  checked but doesn't set the reference (it's a different plasma). Blanks
  aren't checked. Because study samples set the reference, a batch where
  every QC failed is still caught, and if every file is healthy, nothing is
  flagged. By default (`flag`) a failed file stays in the feature table but
  shapes nothing else: it's never a tuning QC or the obiwarp reference,
  peakGroups adjusts it from the files around it instead of fitting it, and
  it can't make a feature qualify (its peaks still join features, like a
  blank's). So the other files come out as with `exclude`. Suggested paper wording: *"Within each analytical batch, a
  reference peak count was defined as the 75th percentile of the peak
  counts of the study samples and sQCs. Study samples with fewer than 25%,
  and QC injections (sQC and ltQC) with fewer than 35%, of this reference
  were considered failed injections. They were carried through
  preprocessing without contributing to parameter tuning, alignment or
  feature definition, and excluded from downstream analysis."*
- **Alignment, peakGroups** (default; xcms's original method): compounds
  with a peak in at least 90% of the non-blank files are found by a first,
  wide peak-density grouping on the RTs before alignment. Each non-blank
  file is fitted on its own: a smooth curve (loess, span 0.3) through those
  compounds' RT deviations from their median over the files. Blanks, and
  files with peaks in under half of the compounds, are adjusted from the
  fitted files before and after them in injection order; so are failed
  injections, which also don't count towards the 90%. Settings are fixed
  (`PEAKGROUPS_SETTINGS`), not tuned; why peakGroups: `DEVELOPMENT.md`.
  Suggested paper wording: *"Retention times were aligned with the xcms
  peakGroups method, using compounds detected in at least 90% of the
  non-blank injections; each injection was aligned by its own loess fit
  (span 0.3), and blanks were adjusted from the neighbouring injections."*
- **Alignment, obiwarp** (`alignment=obiwarp`): each file is aligned to one
  reference QC (the non-flagged sQC nearest the median injection order)
  separately, with xcms's default obiwarp settings. obiwarp's cut at
  scan-time gaps is switched off: MRT files have a short lockmass gap every
  30 s, the first right after scan 1, so with xcms's default only each
  file's first 0.1 s was aligned. A file obiwarp can't align is excluded,
  but if more than 5% of a group's files fail, the run stops: that many
  points to a systematic problem, not bad files.
- **Grouping**: peak-density `bw` and `binSize` are tuned with IPO on the
  aligned ltQCs, up to 5 per batch. IPO's search starts at `bw` 0.5-2x the
  QC peaks' median width and `mzwid` 0.005-0.015 Da rather than its defaults
  for older HPLC methods (22-38 s, 0.015-0.035 Da). IPO's score assumes
  every file is the same sample: ltQC is the same material across the study,
  while sQCs are pooled per batch and differ between batches (used only as a
  fallback, never mixed with ltQC). Study samples are never used. A group
  with too few usable QCs gets fixed values previously tuned for the same
  method.
- **Blanks** (and failed injections) go through alignment and gap filling
  but can't make a feature on their own: a feature must be present in ≥ 20%
  of the files of some non-blank sample type. The `Sample`/`sQC`/`ltQC`
  count columns leave failed injections out. Every feature still gets blank values for blank
  filtering later, and a `Blank` column: the number of blank files with a
  detected (not gap-filled) peak, like xcms's `Sample`/`sQC`/`ltQC` columns.

See `DEVELOPMENT.md` for running the tests and the design decisions.
