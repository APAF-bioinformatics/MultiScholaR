# Audit probe (never merge): analyses with a group of one sample, all omics; the page's texts without a comparison.
for (file in c("test-kit204-prot-da-not-tested.R", "test-omic-da-module.R")) {
  for (expr in parse(test_path(file))) if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) try(eval(expr), silent = TRUE)
}
.ag <- function(...) cat("AG", ..., "\n")
.ag_quiet <- function(expr) { value <- NULL; utils::capture.output(value <- suppressWarnings(suppressMessages(expr))); value }

test_that("AG page texts, proteomics, no comparison saved, filter done", {
  seen <- omicDaW1Case("prot_no_contrasts")$captures
  .ag("open list:", encodeString(seen$open$values[["contrasts_display"]]))
  .ag("open status:", encodeString(seen$open$values[["da_status"]]))
  .ag("after press:", encodeString(paste(seen$run_no_contrasts$notes, collapse = " || ")))
  .ag("after press status:", encodeString(seen$run_no_contrasts$values[["da_status"]]))
  expect_true(TRUE)
})

.ag_three <- function(g3 = 1L, names = c("A", "B", "C"), n = 60L) {
  sizes <- c(4L, 4L, g3)
  design <- data.frame(Run = paste0("S", seq_len(sum(sizes))), group = rep(names, sizes), replicates = sequence(sizes), stringsAsFactors = FALSE)
  design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
  set.seed(5)
  values <- matrix(rnorm(n * nrow(design), 20, 0.4), n, nrow(design), dimnames = list(sprintf("F%02d", seq_len(n)), design$Run))
  values[1:10, design$group == names[2]] <- values[1:10, design$group == names[2]] + 2
  list(design = design, values = values)
}
for (names in list(c("A", "B", "C"), c("0h", "24h", "2h"))) local({
  groups <- names
  entries <- c(sprintf("BA=group%s-group%s", groups[2], groups[1]), sprintf("CA=group%s-group%s", groups[3], groups[1]))
  test_that(paste("AG proteomics", groups[1]), {
    data <- .ag_three(names = groups)
    object <- k204Object(data$values, data$design)
    run <- function(rule) withr::with_options(list(MultiScholaR.one_sample_group_rule = rule), {
      k204MockFigures()
      fixture <- k204Owner(object)
      contrasts <- data.frame(contrasts = c("BA", "CA"), full_format = entries, friendly_names = c("BA", "CA"))
      manifest <- k204Click(fixture, contrasts)
      list(m = manifest, long = lapply(names(manifest$results), function(x) k204Long(fixture, manifest, x)))
    })
    new <- run(NULL); old <- run("tested")
    .ag("prot", groups[1], "new tested:", names(new$m$results), "| not:", encodeString(paste(unlist(new$m$model$not_estimable), collapse = " ; ")), "| marker", format(new$m$model$one_sample_group), "| old tested:", names(old$m$results))
    expect_length(new$m$results, 1L)
    expect_length(old$m$results, 2L)
    expect_equal(new$long[[1L]]$raw_pvalue, old$long[[1L]]$raw_pvalue)
    fixture <- k204Owner(object); k204MockFigures()
    alone <- tryCatch(k204Click(fixture, data.frame(contrasts = "CA", full_format = entries[2], friendly_names = "CA")), error = conditionMessage)
    .ag("prot only the refused:", encodeString(paste(format(alone), collapse = " ")))
  })
  test_that(paste("AG lipid and metabolite", groups[1]), {
    data <- .ag_three(names = groups)
    table <- tibble::add_column(tibble::as_tibble(as.data.frame(data$values)), database_identifier = rownames(data$values), name = rownames(data$values), .before = 1L)
    contrasts <- data.frame(contrasts = sub("^[^=]*=", "", entries), friendly_names = c("BA", "CA"))
    for (omic in c("lipid", "metabolite")) {
      # second assay lacks three of the second group's samples
      gone <- data$design$Run[data$design$group == groups[2]][2:4]
      tables <- list(pos = table, neg = table[, setdiff(names(table), gone)])
      object <- if (omic == "lipid") methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier", annotation_id_column = "name", design_matrix = data$design, sample_id = "Run", group_id = "group", args = list()) else
        methods::new("MetaboliteAssayData", metabolite_data = tables, metabolite_id_column = "database_identifier", annotation_id_column = "name", design_matrix = data$design, sample_id = "Run", group_id = "group", args = list())
      run <- if (omic == "lipid") runLipidsDA else runMetabolitesDA
      result <- tryCatch(.ag_quiet(run(object, contrasts, "~ 0 + group", 0.05, 0, TRUE, TRUE)), error = function(e) conditionMessage(e))
      if (is.character(result)) { .ag(omic, groups[1], "error", encodeString(result)); next }
      .ag(omic, groups[1], "pos tested:", names(result$contrasts_results$pos$results), "| neg tested:", names(result$contrasts_results$neg$results), "| not:", encodeString(paste(unlist(result$not_estimable), collapse = " ; ")))
    }
    expect_true(TRUE)
  })
})

.ag_trx <- function(contrasts, test, rule = NULL, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  file.copy(list.files(module_ci_trx_corpus(), full.names = TRUE), dir)
  path <- file.path(dir, "design_matrix.tab")
  design <- utils::read.delim(path, stringsAsFactors = FALSE)
  # one sample per row, one of them its own group
  design$replicates <- ave(seq_len(nrow(design)), design$group, FUN = seq_along)
  design$group[design$Run == "Sera_03_r2"] <- "Solo"
  design$replicates[design$group == "Solo"] <- 1L
  utils::write.table(design, path, sep = "\t", quote = FALSE, row.names = FALSE)
  make <- eval(parse(text = gsub('c("RPMI", "Sera")', 'c("RPMI", "Sera", "Solo")', paste(deparse(module_ci_trx_project), collapse = "\n"), fixed = TRUE)))
  fixture <- make(dir, contrasts = contrasts)
  withr::with_options(list(MultiScholaR.one_sample_group_rule = rule),
    out <- module_ci_trx_tabs_journey(fixture, norm = list(ruv_mode = test$ruv), ruviii = "group"))
  out$model <- tryCatch(buildWorkflowAnalysisRecord(fixture$owner)$analyses$differential_abundance$model, error = conditionMessage)
  out
}
for (ruv in c("automatic", "skip")) local({
  mode <- ruv
  test_that(paste("AG RNA", mode), {
    entries <- c("Sera_vs_RPMI=groupSera-groupRPMI", "Solo_vs_RPMI=groupSolo-groupRPMI")
    new <- .ag_trx(entries, list(ruv = mode)); old <- .ag_trx(entries, list(ruv = mode), "tested")
    show <- function(out, label) {
      .ag("RNA", mode, label, "errors:", encodeString(paste(names(out$errors), out$errors, collapse = " ; ")))
      .ag("RNA", mode, label, "tested:", unique(out$da$da_genes_long$comparison), "| ruviii:", encodeString(paste(out$ruviii_status, collapse = " ")))
      .ag("RNA", mode, label, "not:", encodeString(paste(unlist(out$model$not_estimable), collapse = " ; ")), "| marker", format(out$model$one_sample_group), "| formula", format(out$model$formula_used))
      .ag("RNA", mode, label, "notes:", encodeString(substr(paste(vapply(out$notes, function(n) n$message, ""), collapse = " || "), 1, 1500)))
    }
    show(new, "new"); show(old, "tested")
    expect_identical(module_ci_trx_first_contrast(new$da)$PValue, module_ci_trx_first_contrast(old$da)$PValue)
  })
})

test_that("AG removal routes: what is said", {
  d <- data.frame(Run = paste0("s", 1:4), group = c("A", "A", "B", "B"))
  .ag("all groups to one:", format(daOneSampleRemovalNotice(d, d[c(1, 3), ])))
  expect_true(TRUE)
})
