# Audit probe: every reader reads the file named, from odd folder and file names, with a neighbour the name matches.
audnRoot <- function() normalizePath(testthat::test_path("..", "testdata", "e2e"))
audnValue <- function(expr) {
  out <- tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) paste("ERR", class(e)[[1L]], conditionMessage(e)))
  if (is.list(out)) { out$source <- out$path <- out$file <- NULL }
  digest::digest(rapply(list(out), function(x) { attributes(x)[c("problems", "spec")] <- NULL; x }, how = "replace"))
}
audnTables <- function(expr) {
  out <- tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) stop(e))
  data <- as.data.frame(if (is.data.frame(out)) out else out$data)
  data[] <- lapply(data, function(x) { attributes(x) <- attributes(x)["levels"]; x })
  data
}
audnPlaces <- list(
  c("Study [1]", "in.%s", "Study 1", "in.%s"), c("A*", "in.%s", "AB", "in.%s"), c("a?b", "in.%s", "axb", "in.%s"),
  c("Run=2/group=x", "in.%s", "Run=3/group=y", "in.%s"), c("p", "in [1].%s", "p", "in 1.%s"), c("p", "in*.%s", "p", "in2.%s"),
  c("p", "i?.%s", "p", "ix.%s"), c("p", "Run=2.%s", "p", "Run=3.%s"), c("Protein.Ids=9/Run=4", "a [x] = b*.%s", "Protein.Ids=9/Run=4", "a x = bb.%s"))
audnCompare <- function(label, file, read) {
  ext <- tools::file_ext(file)
  plain <- file.path(withr::local_tempdir(), "plain", paste0("in.", ext)); dir.create(dirname(plain)); file.copy(file, plain)
  want <- audnTables(read(plain))
  expect_gt(nrow(want), 0L)
  for (place in audnPlaces) {
    root <- withr::local_tempdir()
    own <- file.path(root, place[[1L]], sprintf(place[[2L]], ext)); other <- file.path(root, place[[3L]], sprintf(place[[4L]], ext))
    for (p in c(own, other)) dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    file.copy(file, own)
    lines <- if (ext %in% c("zip", "parquet", "xlsx")) NULL else readLines(file, warn = FALSE)
    if (is.null(lines)) writeLines("other", other) else writeLines(utils::head(lines, max(2L, length(lines) %/% 2L)), other)
    before <- tools::md5sum(other)
    expect_identical(audnTables(read(own)), want, info = paste(label, own))
    expect_identical(tools::md5sum(other), before)
  }
}
test_that("proteomics readers", {
  r <- audnRoot(); f <- function(...) file.path(r, ...)
  audnCompare("diann", f("prot_dia", "report.tsv"), function(p) importProteomicsData("diann", p))
  audnCompare("limpa", f("prot_dia_limpa", "report.tsv"), function(p) importProteomicsData("diann", p))
  parquet <- withr::local_tempfile(fileext = ".parquet")
  arrow::write_parquet(as.data.frame(vroom::vroom(f("prot_dia", "report.tsv"), show_col_types = FALSE)), parquet)
  audnCompare("diann parquet", parquet, function(p) importProteomicsData("diann", p))
  audnCompare("fragpipe", f("prot_lfq_fragpipe", "combined_protein.tsv"), function(p) importProteomicsData("fragpipe", p))
  audnCompare("maxquant", f("prot_lfq_maxquant", "proteinGroups.txt"), function(p) importProteomicsData("maxquant", p))
  audnCompare("tmt", f("prot_tmt_pd", "pd_tmt_peptides.tsv"), function(p) importProteomicsData("pd_tmt", p))
})
test_that("PSM export, table and zip, with its detection", {
  options <- list(q_threshold = 0.01, interference_cut = NULL, mapping = NULL)
  psm <- kit302WritePsm(kit302PlantedPsms(), withr::local_tempfile(fileext = ".txt"))
  read <- function(p) importProteomicsData("pd_tmt", p, list(psm_rollup = options))
  audnCompare("psm", psm, read)
  audnCompare("psm detect", psm, function(p) data.frame(k = detectProtImportPsmFile(p)$kind, n = detectProtImportPsmFile(p)$n_matches))
  zip <- kit302WriteZip(list(`a [1].txt` = psm), withr::local_tempfile(fileext = ".zip"))
  plain <- kit302WriteZip(list(`a.txt` = psm), withr::local_tempfile(fileext = ".zip"))
  audnCompare("psm zip", zip, read)
  a <- audnTables(read(zip)); b <- audnTables(read(plain))
  expect_identical(dim(a), dim(b)); expect_identical(a$Abundance, b$Abundance)
})
test_that("lipid, metabolite and RNA readers, headers and previews", {
  r <- audnRoot(); f <- function(...) file.path(r, ...)
  audnCompare("lipidsearch", f("lipid_canonical", "lipidsearch_lcms_pos.txt"), function(p) importLipidSearchData(p))
  audnCompare("metab", f("metab_lc", "lcms_pos_features.tsv"), function(p) importMetabMSDIALData(p))
  audnCompare("counts", f("trx_screen", "counts.tsv"), function(p) readOmicsImportTable(p))
  for (x in list(f("lipid_canonical", "lipidsearch_lcms_pos.txt"), f("metab_lc", "lcms_pos_features.tsv"), f("trx_screen", "counts.tsv")))
    audnCompare("headers", x, function(p) data.frame(h = readOmicsImportHeaders(p)))
})
# A whole saved table, every read route, beside a neighbour store with other values under the same relative names.
test_that("saved tables read by every route beside a neighbour holding other values", {
  identity <- list(input = "i", design = "d", parameters = "p", selectors = "s", software = "v")
  for (place in audnPlaces[1:4]) {
    root <- withr::local_tempdir(); mine <- NULL
    values <- list(own = data.frame(id = c("a", "b", "c"), Run = c("r1", "r2", "r3"), group = c("g", "h", "g"), v = c(1, 2, 3)),
      other = data.frame(id = c("a", "b", "c"), Run = "WRONG", group = "WRONG", v = -1))
    refs <- lapply(c(own = 1L, other = 3L), function(i) {
      side <- if (i == 1L) "own" else "other"
      dir <- file.path(root, place[[i]], "state"); dir.create(dir, recursive = TRUE)
      store <- newWorkflowEntityStore(dir, "P", "W", max_cache_bytes = 0)
      list(store = store, ref = saveWorkflowTable(store, values[[side]], "request", identity, "id"))
    })
    # give the neighbour the same payload path below its folder, so that a wildcard read would find it
    ownFiles <- list.files(file.path(root, place[[1L]]), recursive = TRUE, all.files = TRUE, pattern = "parquet$")
    otherFiles <- list.files(file.path(root, place[[3L]]), recursive = TRUE, all.files = TRUE, pattern = "parquet$", full.names = TRUE)
    expect_gt(length(ownFiles), 0L)
    for (name in ownFiles) { to <- file.path(root, place[[3L]], name); dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); if (!file.exists(to)) file.copy(otherFiles[[1L]], to) }
    s <- refs$own$store; ref <- refs$own$ref; want <- values$own
    same <- function(x) expect_equal(as.data.frame(if (is.data.frame(x)) x else x$data)[names(want)], want, ignore_attr = TRUE, info = place[[1L]])
    same(readSavedWorkflowTable(s, ref, names(want), limit = 10L))
    same(readSavedWorkflowTable(s, ref, names(want), keys = c("a", "b", "c"), limit = 10L))
    same(readWorkflowSelectedOrdinals(s, ref, names(want), 1:3))
    for (reader in c("arrow", "duckdb", "fastduckdb")) {
      scope <- newWorkflowTableReadScope(s, ref, reader = reader)
      got <- list(); streamWorkflowTableRows(scope, names(want), function(data, offset, row_names) got[[length(got) + 1L]] <<- data)
      releaseWorkflowTableReadScope(scope)
      same(do.call(rbind, got))
    }
  }
})
