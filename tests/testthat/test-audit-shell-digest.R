# audit-shell-1224: without the one added help line the two pages hash to the values frozen before.
test_that("the re-frozen digests follow from the one added help line only", {
  lines <- parse(test_path("test-omic-norm-module.R"))
  env <- new.env(parent = asNamespace("MultiScholaR"))
  for (e in as.list(lines)) if (is.call(e) && identical(as.character(e[[1L]]), "<-") && is.name(e[[2L]]) && is.call(e[[3L]])) try(eval(e, env), silent = TRUE)
  line <- as.character(shiny::helpText(paste("To continue on another day, use the export button above when normalisation is finished.",
    "Without it, you start again from the import.")))
  old <- c(lipid = "72386803ff69aa3a09545d0fa73a45aa6d4ab7ddb4cab24dfca0eff4aa808b10", metab = "e0c425a11c4bd8971cd02bca144cac8e39ce3177bd6256c58b2234bd339ee463")
  for (omic in names(old)) {
    html <- env$omicNormHtml(get(sprintf("mod_%s_norm_ui", omic), asNamespace("MultiScholaR"))("norm"))
    expect_equal(lengths(regmatches(html, gregexpr(line, html, fixed = TRUE))), 1L)
    stripped <- sub(paste0("[ \n]*", gsub("([().])", "\\\\\\1", line)), "", html)
    expect_identical(digest::digest(stripped, algo = "sha256", serialize = FALSE), old[[omic]])
  }
})
