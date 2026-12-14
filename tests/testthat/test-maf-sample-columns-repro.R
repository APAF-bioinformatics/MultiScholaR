# Reproduction: a standard MetaboLights MAF (no `metabolite` / `is_internal_standard` markers)
# goes through the metabolomics import preview and must offer only its sample columns.

maf_repro_fixture <- function() {
  samples <- c("S1", "S2", "S3", "S4")
  maf <- data.frame(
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
    S3 = c(9e5, 1.8e5, 3.1e4), S4 = c(1.05e6, 2.1e5, 3.2e4),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  path <- tempfile(pattern = "maf_fixture_", fileext = ".tsv")
  utils::write.table(maf, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  list(path = path, samples = samples)
}

test_that("a standard MAF's annotation columns are not taken as samples by the import preview", {
  fx <- maf_repro_fixture()
  on.exit(unlink(fx$path), add = TRUE)
  preview <- suppressWarnings(previewOmicsImport(fx$path, omicGuiConfig("metabolomics")$import))
  taken <- preview$import_result$sample_columns
  expect_identical(sort(taken), sort(fx$samples))
  expect_identical(
    intersect(taken, c("mass_to_charge", "charge", "retention_time",
      "smallmolecule_abundance_sub", "smallmolecule_abundance_stdev_sub",
      "smallmolecule_abundance_std_error_sub")),
    character(0))
})
