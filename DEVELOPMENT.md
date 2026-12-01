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

## Known rough edges

- `IPO::optimizeRetGroup()` (retention-time/correspondence optimization) is a
  first integration of the legacy `IPO` package — less battle-tested than the
  centWave (`IPO2`) side. Watch it closely on new data.
- Retgroup search doesn't checkpoint mid-run yet, unlike centWave's -- an
  interrupted run re-does the whole DoE search from scratch (the final result
  is still cached to `retgroup_params.rds` once it completes). A safe
  round-boundary checkpoint is feasible (see `retGroupCalcExperimentsCluster`
  in the `IPO` package source) but not yet implemented -- deliberately held
  off since it'd only ever be a warm-start, not a true resume.
