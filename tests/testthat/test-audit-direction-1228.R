# Audit only, never merged. 8 proteins higher in KO, 2 higher in WT, a real limma fit both ways round: which proteins go
# into the up and the down list of the enrichment, and what the figure of each list is called.
test_that("audit: the enrichment up list holds the proteins higher in the first-named group", {
    group <- factor(rep(c("KO", "WT"), each = 4L)); design <- stats::model.matrix(~ 0 + group); colnames(design) <- paste0("group", levels(group))
    set.seed(3); v <- matrix(10 + stats::rnorm(240, 0, 0.05), 30L, 8L); v[1:8, 1:4] <- v[1:8, 1:4] + 4; v[9:10, 5:8] <- v[9:10, 5:8] + 4
    higher <- list(KO = paste0("P", 1:8), WT = paste0("P", 9:10)); con <- c(KO_vs_WT = "groupKO-groupWT", WT_vs_KO = "groupWT-groupKO")
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), limma::makeContrasts(contrasts = unname(con), levels = design)))
    tables <- lapply(seq_along(con), function(i) { t <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none")
        data.frame(Protein.IDs = paste0("P", 1:30), log2FC = t$logFC, raw_pvalue = t$P.Value, fdr_qvalue = t$adj.P.Val) })
    names(tables) <- names(con); got <- list()
    answer <- list(result = data.frame(source = "GO:BP", p_value = 0.01, term_size = 10L, intersection_size = 3L, term_name = "a term", term_id = "GO:1"),
        meta = list(query_metadata = list(user_threshold = 0.05)))
    testthat::local_mocked_bindings(perform_enrichment = function(data_subset, protein_id_column, contrast, direction, ...) {
        got[[paste(contrast, direction)]] <<- sort(as.character(data_subset[[protein_id_column]])); answer }, saveSelfContainedWidget = function(...) invisible(NULL))
    da <- methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrast = names(tables)), da_data = tables, design_matrix = data.frame(sample = "S1"))
    res <- suppressWarnings(suppressMessages(processEnrichments(da, "9606", q_cutoff = 0.05, pathway_dir = withr::local_tempdir(), exclude_iea = FALSE,
        protein_id_column = "Protein.IDs", contrast_names = names(tables))))
    for (n in names(got)) cat("AUDE", n, "| list:", paste(got[[n]], collapse = " "), "\n")
    for (n in names(con)) { first <- sub("_vs_.*", "", n); second <- sub(".*_vs_", "", n)
        expect_identical(got[[paste(n, "up")]], sort(higher[[first]])); expect_identical(got[[paste(n, "down")]], sort(higher[[second]]))
        both <- resolveEnrichmentDirectionPlot(res, n, c("up", "down")); title <- if (is.null(both)) NA else plotly::plotly_build(both)$x$layout$title
        cat("AUDE", n, "| page title:", if (is.list(title)) title$text else title, "| up:", buildEnrichmentGgplot(answer, n, "up")$labels$title, "\n")
        expect_match(paste(unlist(title), collapse = " "), paste(first, "compared with", second)) }
})
