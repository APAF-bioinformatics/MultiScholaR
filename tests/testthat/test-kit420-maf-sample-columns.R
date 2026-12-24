# KIT-420: a standard MetaboLights MAF (no KIT-326 markers) read by the MS-DIAL readers offers only its run columns.
# Promoted from the maf-repro test (df4791c5); the fixture helper stays in this file.

kit420_maf_fixture <- function(extra = list(), drop = character(0), nrow_out = 3L) {
  base <- list(
    database_identifier = c("CHEBI:1", "CHEBI:2", "CHEBI:3"),
    chemical_formula = c("C6H12O6", "C5H5N5", "C2H6O"),
    smiles = c("OCC1OC(O)C(O)C(O)C1O", "Nc1ncnc2[nH]cnc12", "CCO"),
    inchi = c("InChI=1S/a", "InChI=1S/b", "InChI=1S/c"),
    metabolite_identification = c("glucose", "adenine", "ethanol"),
    mass_to_charge = c(180.063, 135.054, 46.042),
    fragmentation = c("", "", ""),
    modifications = c("", "", ""),
    charge = c(1, 1, 1),
    retention_time = c(5.2, 3.1, 1.4),
    taxid = c("", "", ""),
    species = c("", "", ""),
    database = c("ChEBI", "ChEBI", "ChEBI"),
    database_version = c("v1", "v1", "v1"),
    reliability = c("1", "1", "2a"),
    uri = c("u1", "u2", "u3"),
    search_engine = c("", "", ""),
    search_engine_score = c("", "", ""),
    smallmolecule_abundance_sub = c(1000, 500, 20),
    smallmolecule_abundance_stdev_sub = c(10, 5, 2),
    smallmolecule_abundance_std_error_sub = c(5, 2.5, 1),
    S1 = c(1e6, 2e5, 3e4), S2 = c(1.1e6, 2.2e5, 2.9e4),
    S3 = c(9e5, 1.8e5, 3.1e4), S4 = c(1.05e6, 2.1e5, 3.2e4)
  )
  for (nm in names(extra)) base[[nm]] <- extra[[nm]]
  base <- base[setdiff(names(base), drop)]
  maf <- as.data.frame(base, check.names = FALSE, stringsAsFactors = FALSE)
  path <- tempfile(pattern = "kit420_maf_", fileext = ".tsv")
  utils::write.table(maf, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  list(path = path, headers = names(maf), samples = c("S1", "S2", "S3", "S4"))
}

kit420_six <- c("mass_to_charge", "charge", "retention_time", "smallmolecule_abundance_sub",
  "smallmolecule_abundance_stdev_sub", "smallmolecule_abundance_std_error_sub")

test_that("KIT-420 check 1: the metabolomics import preview offers only the runs of a standard MAF", {
  fx <- kit420_maf_fixture()
  on.exit(unlink(fx$path), add = TRUE)
  preview <- suppressWarnings(previewOmicsImport(fx$path, omicGuiConfig("metabolomics")$import))
  taken <- preview$import_result$sample_columns
  expect_identical(sort(taken), sort(fx$samples))
  expect_identical(intersect(taken, kit420_six), character(0))
})

test_that("KIT-420 check 3b: numeric listed columns (taxid, search_engine_score, NMR) are not samples", {
  fx <- kit420_maf_fixture(extra = list(taxid = c(9606, 9606, 9606), search_engine_score = c(0.5, 0.6, 0.7)))
  on.exit(unlink(fx$path), add = TRUE)
  preview <- suppressWarnings(previewOmicsImport(fx$path, omicGuiConfig("metabolomics")$import))
  expect_identical(sort(preview$import_result$sample_columns), sort(fx$samples))

  nmr <- kit420_maf_fixture(
    extra = list(chemical_shift = c(3.2, 1.1, 7.0), multiplicity = c(1, 2, 3)),
    drop = c("mass_to_charge"))
  on.exit(unlink(nmr$path), add = TRUE)
  preview <- suppressWarnings(previewOmicsImport(nmr$path, omicGuiConfig("metabolomics")$import))
  expect_identical(sort(preview$import_result$sample_columns), sort(nmr$samples))
})

test_that("KIT-420 check 2 and 3: the reader leaves the annotation columns out; id and annotation proposals are as before", {
  fx <- kit420_maf_fixture()
  on.exit(unlink(fx$path), add = TRUE)
  res <- suppressMessages(importMetabMSDIALData(fx$path))
  expect_identical(sort(res$sample_columns), sort(fx$samples))
  expect_identical(res$annotation_columns, setdiff(fx$headers, fx$samples))
  # Guard (passes on base): the MS-DIAL defaults find none of their names in a standard MAF.
  for (nm in c("metabolite_id", "annotation", "rt", "mz", "adduct")) {
    expect_true(is.null(res$detected_columns[[nm]]) || all(is.na(res$detected_columns[[nm]])), info = nm)
  }
  expect_identical(res$format, "msdial")
  expect_identical(res$is_pattern, "^IS_|_d[0-9]+$|ISTD|^IS-|\\(d[0-9]+\\)")
})

test_that("KIT-420 check 3d: lipidomics mirror, route and reader", {
  fx <- kit420_maf_fixture()
  on.exit(unlink(fx$path), add = TRUE)
  preview <- suppressWarnings(previewOmicsImport(fx$path, omicGuiConfig("lipidomics")$import))
  expect_identical(sort(preview$import_result$sample_columns), sort(fx$samples))
  res <- suppressMessages(importLipidMSDIALData(fx$path))
  expect_identical(sort(res$sample_columns), sort(fx$samples))
  expect_identical(res$annotation_columns, setdiff(fx$headers, fx$samples))
  expect_identical(res$format, "msdial")
})

test_that("KIT-420 check 3c (guard): a taxid filled only in a late, unsampled row (1003) stays annotation", {
  n <- 1100L
  taxid <- rep("", n)
  taxid[1003L] <- "9606"
  path <- tempfile(pattern = "kit420_sparse_", fileext = ".tsv")
  on.exit(unlink(path), add = TRUE)
  maf <- data.frame(
    database_identifier = paste0("CHEBI:", seq_len(n)),
    metabolite_identification = paste0("m", seq_len(n)),
    taxid = taxid,
    S1 = seq_len(n) * 1.5, S2 = seq_len(n) * 2.5,
    stringsAsFactors = FALSE)
  utils::write.table(maf, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  res <- suppressMessages(importMetabMSDIALData(path))
  # KIT-410's recovery read the late number (row 1003, off the sampled rows) as a number ...
  expect_type(res$data$taxid, "double")
  expect_identical(res$data$taxid[[1003L]], 9606)
  # ... and the standard MAF rule still keeps taxid out of the samples.
  expect_identical(res$sample_columns, c("S1", "S2"))
  expect_true("taxid" %in% res$annotation_columns)
})

test_that("KIT-420 check 4 (guards): unrecognised layouts and the marker MAF are unchanged", {
  # No metabolite_identification / database_identifier: numeric retention_time is still a sample; charge is a known
  # annotation column of Progenesis QI and is not (UX audit G1-03).
  path <- tempfile(pattern = "kit420_other_", fileext = ".tsv")
  on.exit(unlink(path), add = TRUE)
  other <- data.frame(feature = c("a", "b", "c"), charge = c(1, 1, 2), retention_time = c(1.1, 2.2, 3.3),
    S1 = c(10, 20, 30), stringsAsFactors = FALSE)
  utils::write.table(other, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  res <- suppressMessages(importMetabMSDIALData(path))
  expect_identical(res$sample_columns, c("retention_time", "S1"))

  # A sample column named outside the list is kept as a sample in a standard MAF.
  fx <- kit420_maf_fixture(extra = list(QC_pool = c(5, 6, 7)))
  on.exit(unlink(fx$path), add = TRUE)
  res <- suppressMessages(importMetabMSDIALData(fx$path))
  expect_identical(sort(res$sample_columns), sort(c(fx$samples, "QC_pool")))

  # KIT-326 marker MAF: its own reader's result is unchanged.
  mk <- kit420_maf_fixture(extra = list(metabolite = c("m1", "m2", "m3"), is_internal_standard = c(0, 0, 1)))
  on.exit(unlink(mk$path), add = TRUE)
  res <- suppressMessages(importMetabolightsMafData(mk$path))
  expect_identical(sort(res$sample_columns), sort(mk$samples))
  expect_identical(res$format, "metabolights_maf")
})
