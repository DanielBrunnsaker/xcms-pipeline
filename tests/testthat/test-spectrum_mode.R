test_that("ms1_spectrum_mode reads the MS1 spectrum, ignoring centroided MS2", {
  text <- tolower(paste0(
    '<spectrum index="0"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>',
    '<cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum" value=""/></spectrum>',
    '<spectrum index="1"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>',
    '<cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/></spectrum>'
  ))
  expect_equal(ms1_spectrum_mode(text), "profile")
})

test_that("ms1_spectrum_mode skips MS2 spectra that come first", {
  text <- tolower(paste0(
    '<spectrum index="0"><cvParam accession="MS:1000511" name="ms level" value="2"/>',
    '<cvParam accession="MS:1000128" name="profile spectrum" value=""/></spectrum>',
    '<spectrum index="1"><cvParam accession="MS:1000511" name="ms level" value="1"/>',
    '<cvParam accession="MS:1000127" name="centroid spectrum" value=""/></spectrum>'
  ))
  expect_equal(ms1_spectrum_mode(text), "centroid")
})

test_that("ms1_spectrum_mode returns NA with no MS1 spectrum in view", {
  expect_true(is.na(ms1_spectrum_mode("<mzml><run>")))
})
