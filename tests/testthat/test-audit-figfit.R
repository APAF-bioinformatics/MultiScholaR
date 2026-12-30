library(testthat)

# Independent audit probe of long and short titles in figures and heat maps, on screen and in saved files, for the four
# omics. It writes files and facts ("AFF ...") into MULTISCHOLAR_SCREENS_DIR; synthetic data only.

affDir <- function(...) {
    path <- file.path(Sys.getenv("MULTISCHOLAR_SCREENS_DIR"), ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}
aff <- function(...) {
    line <- paste("AFF", paste(..., collapse = " "))
    cat(line, "\n", file = stderr())
    cat(line, "\n", file = affDir("facts.txt"), append = TRUE)
}
affTry <- function(expr) tryCatch(expr, error = function(e) paste0("<error> ", class(e)[[1L]], ": ", conditionMessage(e)))
affHead <- function() exists("omicsHeatmapTitleFits", envir = asNamespace("MultiScholaR"), inherits = FALSE)

# case = c(numerator, denominator); the title says "X compared with Y"
affCases <- list(
    short = c("B", "A"),
    mid = c("Treated_24h", "Control_24h"),
    long = c("Sera_heat_inactivated_donor_serum", "RPMI_glucose_limited_minimal_medium"),
    xlong = c("Sera_heat_inactivated_donor_serum_day_28_after_second_boost_high_dose", "RPMI_glucose_limited_minimal_medium_day_28_after_second_boost_none"),
    accents = c("Stéatose_hépatique_avancée_traitée_TNFα_élevé", "Contrôle_négatif_non_traité_à_jeun_IFNβ_réduit"),
    oneword = c(strrep("Supercalifragilistic", 6L), "Control"),
    dots = c("Sera.heat.inactivated.donor.serum.high.dose.28d", "RPMI.glucose.limited.minimal.medium.low.dose.28d"))

affValues <- function(n = 30L) {
    set.seed(11L)
    m <- matrix(stats::rnorm(n * 8L, 20, 1), n, 8L, dimnames = list(sprintf("F%03d", seq_len(n)), paste0("sample_", 1:8)))
    m[seq_len(n %/% 2L), 5:8] <- m[seq_len(n %/% 2L), 5:8] + 3
    m
}

affLong <- function(omic, values, names, assays = "LCMS_Pos") {
    n <- nrow(values)
    fc <- rowMeans(values[, 5:8]) - rowMeans(values[, 1:4])
    friendly <- paste0(names[[1L]], "_vs_", names[[2L]])
    expression <- paste0("group", names[[1L]], "-group", names[[2L]])
    long <- data.frame(comparison = if (omic %in% c("lipidomics", "metabolomics")) expression else friendly,
        friendly_name = friendly, numerator = names[[1L]], denominator = names[[2L]], raw_pvalue = 10^-(1 + abs(fc)),
        fdr_qvalue = 0.001 + seq_len(n) / 1000, fdr_value_bh = 0.001 + seq_len(n) / 1000, stringsAsFactors = FALSE)
    long$significant <- ifelse(fc > 1, "Up", ifelse(fc < -1, "Down", "NS"))
    feature <- paste0("Feature_", seq_len(n))
    switch(omic,
        proteomics = {
            long$Protein.Ids <- rownames(values); long$log2FC <- fc; long$gene_names <- feature; long$gene_name <- feature
            long$fdr_value_bh_adjustment <- long$fdr_value_bh
        },
        lipidomics = { long$lipid_id <- rownames(values); long$lipid_name <- feature; long$logFC <- fc },
        metabolomics = { long$metabolite_id <- rownames(values); long$metabolite_name <- feature; long$logFC <- fc },
        transcriptomics = {
            long$GeneID <- rownames(values); long$GeneName <- feature; long$logFC <- fc
            long$FDR <- long$fdr_value_bh; long$PValue <- long$raw_pvalue; long$DisplaySymbol <- feature
        })
    if (omic %in% c("lipidomics", "metabolomics")) long <- do.call(rbind, lapply(assays, function(a) transform(long, assay = a)))
    long
}

affResults <- function(omic, names, n = 30L) {
    values <- affValues(n)
    design <- data.frame(Run = colnames(values), group = rep(c(names[[2L]], names[[1L]]), each = 4L), stringsAsFactors = FALSE)
    long <- affLong(omic, values, names)
    if (omic == "transcriptomics") return(list(da_genes_long = long, significance_method = "bh", read_source = function(ids)
        list(values = values[intersect(ids, rownames(values)), , drop = FALSE], design = design, sample_id = "Run",
            group_id = "group", corrected = TRUE)))
    if (omic == "proteomics") return(list(da_proteins_long = long, theObject = methods::new("ProteinQuantitativeData",
        protein_quant_table = data.frame(Protein.Ids = rownames(values), values, stringsAsFactors = FALSE, check.names = FALSE),
        design_matrix = design, sample_id = "Run", group_id = "group", protein_id_column = "Protein.Ids", args = list())))
    table <- data.frame(id = rownames(values), name = paste0("Feature_", seq_len(n)), values, check.names = FALSE)
    if (omic == "lipidomics") {
        names(table)[1:2] <- c("lipid_id", "lipid_name")
        list(da_lipids_long = long, theObject = createLipidomicsAssayData(lipid_data = list(LCMS_Pos = table), design_matrix = design,
            lipid_id_column = "lipid_id", annotation_id_column = "lipid_name", sample_id = "Run", group_id = "group"))
    } else {
        names(table)[1:2] <- c("metabolite_id", "metabolite_name")
        list(da_metabolites_long = long, theObject = createMetaboliteAssayData(metabolite_data = list(LCMS_Pos = table),
            design_matrix = design, metabolite_id_column = "metabolite_id", annotation_id_column = "metabolite_name",
            sample_id = "Run", group_id = "group"))
    }
}

affHeatmap <- function(omic, names, tree = "none", labels = FALSE, n = 30L, top = 50L) {
    results <- affResults(omic, names, n)
    friendly <- paste0(names[[1L]], "_vs_", names[[2L]])
    contrast <- if (omic == "proteomics") paste0(friendly, "=group", names[[1L]], "-group", names[[2L]]) else friendly
    args <- list(results, contrast, tree_cut_method = tree, n_clusters = 3)
    if (omic == "proteomics") args$top_n_genes <- top else args$top_n <- top
    args[[switch(omic, proteomics = , transcriptomics = "show_gene_names", lipidomics = "show_lipid_names", "show_metabolite_names")]] <- labels
    kernel <- switch(omic, proteomics = generateProtDAHeatmap, lipidomics = generateLipidDAHeatmap,
        metabolomics = generateMetabDAHeatmap, transcriptomics = generateTrxDAHeatmap)
    suppressMessages(suppressWarnings(do.call(kernel, args)))
}

affOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

test_that("AFF 1: Save Heatmap, every omic, short and long names", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (omic in affOmics) for (case in names(affCases)) for (variant in c("plain", "tree")) {
        made <- affTry(affHeatmap(omic, affCases[[case]], tree = if (variant == "tree") "k_clusters" else "none", labels = variant == "tree"))
        if (is.character(made) || is.null(made)) {
            aff("1", omic, case, variant, "NO HEAT MAP:", if (is.null(made)) "NULL" else made)
            next
        }
        name <- paste(omic, case, variant, sep = "--")
        devices <- grDevices::dev.list()
        saved <- affTry(suppressMessages(save_heatmap_products(made$plot, made$row_clusters, list(a = 1), affDir("save", "x"), name)))
        aff("1", name, "| title:", gsub("\n", " // ", made$plot@column_title, fixed = TRUE), "| written:", length(saved$written), "failed:",
            length(saved$failed), "| devices as before:", identical(devices, grDevices::dev.list()))
        expect_length(saved$failed, 0L)
    }
})

test_that("AFF 2: names of growing length around the width of the picture (saved)", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (k in seq(20L, 74L, by = 3L)) {
        text <- substr(strrep("Mw_group_name_", 12L), 1L, k)
        made <- affHeatmap("metabolomics", c(text, "Ctl"))
        suppressMessages(save_heatmap_products(made$plot, NULL, list(a = 1), affDir("sweep", "x"), sprintf("sweep-%03d", k)))
        aff("2", k, "| title:", made$plot@column_title)
    }
    expect_true(TRUE)
})

test_that("AFF 3: the files lipidomics and metabolomics write by themselves", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (omic in c("lipidomics", "metabolomics")) for (case in c("short", "long", "accents")) {
        write <- if (omic == "lipidomics") outputLipidDaResultsAllContrasts else outputMetabDaResultsAllContrasts
        out <- affDir("auto", paste(omic, case, sep = "--"), "x")
        set.seed(5L)
        said <- affTry(suppressMessages(suppressWarnings(write(affResults(omic, affCases[[case]]), file.path(dirname(out), "tables"),
            file.path(dirname(out), "figures")))))
        aff("3", omic, case, "->", format(said), "| files:", paste(list.files(file.path(dirname(out), "figures"), recursive = TRUE), collapse = ", "))
    }
    expect_true(TRUE)
})

test_that("AFF 4: volcano figures as each omic makes them, at the sizes the app saves", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (omic in affOmics) for (case in names(affCases)) {
        names <- affCases[[case]]
        results <- affResults(omic, names)
        friendly <- paste0(names[[1L]], "_vs_", names[[2L]])
        set.seed(5L)
        plot <- affTry(suppressMessages(switch(omic,
            proteomics = generateProtDAVolcanoStatic(results, friendly),
            lipidomics = generateLipidDAVolcanoStatic(results, friendly),
            metabolomics = generateMetabDAVolcanoStatic(results, friendly),
            transcriptomics = trxVolcano(results$da_genes_long, friendly)$plot)))
        if (is.character(plot) || is.null(plot)) {
            aff("4", omic, case, "NO VOLCANO:", format(plot))
            next
        }
        size <- if (omic == "proteomics") 7 else 8
        for (type in c("png", "pdf")) {
            set.seed(5L)
            suppressMessages(suppressWarnings(saveFigureFile(affDir("volcano", paste0(omic, "--", case, ".", type)), plot, width = size, height = 7, dpi = 150)))
        }
        aff("4", omic, case, "| title:", plot$labels$title)
        if (omic == "proteomics") {
            data <- results$da_proteins_long
            data$lqm <- -log10(data$fdr_qvalue)
            data$label <- ifelse(data$fdr_qvalue < 0.05, "Significant", "Not sig.")
            data$colour <- factor(ifelse(data$fdr_qvalue < 0.05, "purple", "black"), levels = c("black", "purple"))
            auto <- affTry(plotProtVolcanoAtPValue(data, daComparisonTitle(friendly, paste0("group", names[[1L]], "-group", names[[2L]]))))
            if (is.character(auto)) aff("4 prot auto", auto) else for (type in c("png", "pdf"))
                suppressMessages(suppressWarnings(saveFigureFile(affDir("volcano", paste0("prot-auto--", case, ".", type)), auto, width = 7, height = 7, dpi = 150)))
        }
    }
    expect_true(TRUE)
})

for (mode in c("none", "k2")) test_that(paste("AFF 5: the RNA figures of a whole journey:", mode), {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    norm <- if (mode == "none") list(ruv_mode = "automatic", ruv_design = "none") else
        list(ruv_mode = "automatic", ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2)
    out <- module_ci_trx_tabs_journey(fixture, norm = norm)
    aff("5", mode, "errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
    for (from in c("gene_qc_dir", "publication_graphs_dir")) {
        files <- list.files(fixture$paths[[from]], pattern = "[.](png|pdf|tsv)$", recursive = TRUE)
        for (file in files) file.copy(file.path(fixture$paths[[from]], file), affDir(paste0("rna-", mode), from, file), overwrite = TRUE)
        aff("5", mode, from, paste(files, collapse = ", "))
    }
    expect_true(TRUE)
})

test_that("AFF 6: the heat map on screen at several widths and devices", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (case in names(affCases)) for (width in c(380L, 620L, 950L, 1300L)) for (device in c("ragg", "png")) {
        made <- affHeatmap("transcriptomics", affCases[[case]])
        path <- affDir("screen", paste(case, width, device, "png", sep = "."))
        if (device == "ragg") ragg::agg_png(path, width = width, height = 600, units = "px", res = 72) else
            grDevices::png(path, width = width, height = 600, units = "px", res = 72)
        done <- affTry({
            omicsDrawHeatmap(made$plot)
            "drawn"
        })
        grDevices::dev.off()
        if (done != "drawn") aff("6", case, width, device, done)
    }
    expect_true(TRUE)
})

affLegends <- function(drawn) {
    heat <- drawn@ht_list[[1L]]
    list(matrix = heat@matrix, rows = ComplexHeatmap::row_order(drawn), columns = ComplexHeatmap::column_order(drawn),
        colours = heat@matrix_color_mapping@col_fun(seq(-3, 3, by = 0.25)), levels = heat@matrix_color_mapping@levels,
        groups = heat@top_annotation@anno_list[[1L]]@color_mapping@colors, group_values = heat@top_annotation@anno_list[[1L]]@fun@var_env$value,
        row_dend = as.character(utils::capture.output(utils::str(ComplexHeatmap::row_dend(drawn)))),
        cells = vapply(seq_len(ncol(heat@matrix)), function(j) paste(ComplexHeatmap::map_to_colors(heat@matrix_color_mapping, heat@matrix[, j]), collapse = " "), ""))
}

test_that("AFF 7: values, order, colours, clusters and legends of a wrapped heat map against ComplexHeatmap's own drawing", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (omic in affOmics) for (case in names(affCases)) for (tree in c("none", "k_clusters")) {
        made <- affHeatmap(omic, affCases[[case]], tree = tree)
        original <- made$plot
        grDevices::png(tempfile(fileext = ".png"), width = 10, height = 8, units = "in", res = 72)
        plain <- affLegends(ComplexHeatmap::draw(made$plot))
        screen <- affLegends(omicsDrawHeatmap(made$plot))
        saved <- if (affHead()) affLegends(omicsDrawHeatmap(made$plot, list(), keep_if_fits = TRUE)) else plain
        grDevices::dev.off()
        same <- c(screen = identical(plain, screen), saved = identical(plain, saved), stored = identical(original@column_title, made$plot@column_title))
        aff("7", omic, case, tree, paste(names(same), same, collapse = " "))
        expect_true(all(same))
    }
})

test_that("AFF 8: devices, stray files and errors", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    folder <- withr::local_tempdir()
    withr::local_dir(folder)
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
    short <- affHeatmap("lipidomics", affCases$short)
    long <- affHeatmap("lipidomics", affCases$long)
    pairs <- data.frame(pearson_correlation = seq(0.9, 0.99, length.out = 30L))
    figure <- trxPearsonPlot(pairs, "Sample correlation: after TMM (no unwanted variation removed)")
    fit <- if (affHead()) function() omicsFitFigureTitle(figure, 7, 6) else function() figure
    for (open in 0:3) {
        while (!is.null(grDevices::dev.list())) grDevices::dev.off()
        for (i in seq_len(open)) grDevices::pdf(NULL)
        if (open == 3L) grDevices::dev.set(grDevices::dev.list()[[2L]])
        for (what in c("short", "long", "figure")) {
            before <- list(grDevices::dev.list(), grDevices::dev.cur())
            temp <- list.files(tempdir(), all.files = TRUE)
            if (what == "figure") invisible(fit()) else
                suppressMessages(save_heatmap_products(get(what)$plot, NULL, list(a = 1), file.path(folder, "out"), what))
            aff("8", what, "with", open, "open devices | list and current as before:", identical(before, list(grDevices::dev.list(), grDevices::dev.cur())),
                "| new temp files:", length(setdiff(list.files(tempdir(), all.files = TRUE), temp)), "| Rplots.pdf:", file.exists("Rplots.pdf"))
            if (file.exists("Rplots.pdf")) unlink("Rplots.pdf")
        }
    }
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
    # a heat map that fails while drawing
    log <- tempfile()
    for (title in list("Short", long$plot@column_title)) {
        broken <- ComplexHeatmap::Heatmap(affValues(5L), column_title = title, layer_fun = function(...) stop("my drawing error"))
        temp <- list.files(tempdir(), all.files = TRUE)
        logger::log_appender(logger::appender_file(log))
        result <- save_heatmap_products(broken, NULL, list(a = 1), file.path(folder, "out"), "broken")
        logger::log_appender(logger::appender_console)
        aff("8 broken, title", nchar(title), "| written:", basename(result$written), "| failed:", basename(result$failed), "| devices left:",
            length(grDevices::dev.list()), "| temp left:", length(setdiff(list.files(tempdir(), all.files = TRUE), temp)), "| log:",
            paste(unique(sub(".*ERROR[^ ]* *", "", grep("ERROR", readLines(log), value = TRUE))), collapse = " // "), "| Rplots.pdf:", file.exists("Rplots.pdf"))
        unlink(log)
        grDevices::png(tempfile(fileext = ".png"))
        aff("8 broken on screen:", affTry({
            omicsDrawHeatmap(broken)
            "no error"
        }))
        grDevices::dev.off()
    }
    # no room left: the scratch file cannot be opened
    if (affHead()) testthat::with_mocked_bindings({
        result <- suppressMessages(save_heatmap_products(short$plot, NULL, list(a = 1), file.path(folder, "out"), "noscratch"))
        aff("8 scratch device cannot be opened | written:", basename(result$written), "| failed:", basename(result$failed), "| devices left:", length(grDevices::dev.list()))
    }, omicsOnScratchDevice = function(...) stop("could not open file"), .package = "MultiScholaR")
    testthat::with_mocked_bindings(aff("8 package missing:", affTry(save_heatmap_products(short$plot, NULL, list(), folder, "x"))),
        optionalPackageAvailable = function(package) package != "ComplexHeatmap", .package = "MultiScholaR")
    for (odd in list(NULL, "message", structure(list(), class = "x"))) aff("8 not a heat map:", class(omicsDrawHeatmap(odd)))
    # heat maps without a title, with an empty title, with a title of two lines
    grDevices::png(tempfile(fileext = ".png"))
    for (title in list(character(0), "", "One\nTwo", NA_character_, expression(alpha))) aff("8 title", format(title), "->", affTry({
        plot <- ComplexHeatmap::Heatmap(affValues(5L), column_title = title)
        omicsDrawHeatmap(plot)
        if (affHead()) omicsDrawHeatmap(plot, list(), keep_if_fits = TRUE)
        "drawn"
    }))
    grDevices::dev.off()
    expect_true(TRUE)
})

test_that("AFF 9: the cost of saving a large heat map", {
    skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")))
    for (n in c(50L, 500L, 2000L)) for (case in c("short", "long")) {
        made <- affHeatmap("transcriptomics", affCases[[case]], n = n, top = n)
        gc(reset = TRUE)
        seconds <- system.time(suppressMessages(save_heatmap_products(made$plot, NULL, list(a = 1), withr::local_tempdir(), "x")))[["elapsed"]]
        aff("9", n, "rows", case, "| seconds:", round(seconds, 1), "| peak MB:", round(sum(gc()[, 6L])))
    }
    expect_true(TRUE)
})
