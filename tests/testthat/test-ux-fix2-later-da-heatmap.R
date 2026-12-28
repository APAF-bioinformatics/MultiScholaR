# G2-22 / A1: Save Heatmap says what it wrote, and Copy takes the saved heat map in every omic.

ldaNotes <- function(envir = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    seen$types <- character()
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
            type = c("default", "message", "warning", "error"), session = NULL) {
            seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
            seen$types <- c(seen$types, type[[1L]])
            invisible("notification")
        }, .package = "shiny", .env = envir)
    seen
}

ldaInput <- list(heatmap_contrast = "B_vs_A", heatmap_top_n = 20, heatmap_cluster_method = "complete",
    heatmap_distance_method = "euclidean", heatmap_clustering = "both", heatmap_scaling = "row",
    heatmap_color_scheme = "RdBu", heatmap_tree_cut_method = "none", heatmap_n_clusters = 2,
    heatmap_cut_height = 1, heatmap_min_cluster_size = 2)

ldaPrefixes <- c(proteomics = "prot_", lipidomics = "lipid_", metabolomics = "metab_")

ldaDa <- function(prefix) list(views = list(heatmap = list(save_prefix = prefix)))

ldaMap <- function() {
    ComplexHeatmap::Heatmap(matrix(c(1, 2, 3, 4), 2L, dimnames = list(c("a", "b"), c("s1", "s2"))))
}

test_that("Save Heatmap without a heat map says so, in every omic", {
    for (prefix in ldaPrefixes) {
        seen <- ldaNotes()
        saveOmicDaHeatmap(ldaInput, list(current_heatmap_plot = NULL),
            list(publication_graphs_dir = withr::local_tempdir()), ldaDa(prefix))
        expect_match(paste(seen$notes, collapse = " "), "There is no heat map to save", fixed = TRUE, info = prefix)
    }
})

test_that("Save Heatmap does not say saved when the folder cannot be made", {
    skip_if_not_installed("ComplexHeatmap")
    for (prefix in ldaPrefixes) {
        seen <- ldaNotes()
        root <- withr::local_tempdir()
        blocked <- file.path(root, "graphs")
        writeLines("a file where the folder should be", blocked)
        suppressWarnings(saveOmicDaHeatmap(ldaInput, list(current_heatmap_plot = ldaMap()),
            list(publication_graphs_dir = blocked), ldaDa(prefix)))
        expect_identical(seen$types, "error", info = prefix)
        expect_match(seen$notes, "was not saved", fixed = TRUE, info = prefix)
        expect_match(seen$notes, paste0(prefix, "B_vs_A_heatmap.png"), fixed = TRUE, info = prefix)
        expect_match(seen$notes, file.path(blocked, "Heatmap"), fixed = TRUE, info = prefix)
    }
})

test_that("Save Heatmap names the full folder of the files it wrote", {
    skip_if_not_installed("ComplexHeatmap")
    seen <- ldaNotes()
    graphs <- withr::local_tempdir()
    saveOmicDaHeatmap(ldaInput, list(current_heatmap_plot = ldaMap()), list(publication_graphs_dir = graphs),
        ldaDa("lipid_"))
    expect_identical(seen$types, "message")
    expect_identical(seen$notes, paste("Saved the heat map (PNG and PDF) and its settings to", file.path(graphs, "Heatmap")))
    expect_true(all(file.exists(file.path(graphs, "Heatmap", paste0("lipid_B_vs_A",
        c("_heatmap.png", "_heatmap.pdf", "_heatmap_methods.md"))))))
})

test_that("a comparison without a heat map does not leave the earlier one to be saved", {
    tab <- new.env(parent = emptyenv())
    tab$current_heatmap_plot <- "earlier map"
    tab$current_row_clusters <- c(a = 1)
    expect_null(omicDaStoreHeatmap(NULL, tab))
    expect_null(tab$current_heatmap_plot)
    expect_null(tab$current_row_clusters)
})

ldaPaths <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    names_of <- c("results_dir", "results_summary_dir", "publication_graphs_dir", "time_dir", "qc_dir", "da_output_dir",
        "pathway_dir", "source_dir", "feature_qc_dir")
    paths <- stats::setNames(as.list(file.path(root, names_of)), names_of)
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths
}

ldaCopy <- function(omic, paths) {
    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    utils::capture.output(suppressWarnings(suppressMessages(
        copy(omic, "lda", data.frame(contrasts = "B-A"), data.frame(Sample_ID = "S1"), force = TRUE))))
    list.files(paths$results_summary_dir, recursive = TRUE)
}

test_that("Copy takes a heat map saved with Save Heatmap, also one an earlier version saved", {
    for (omic in names(ldaPrefixes)) {
        paths <- ldaPaths()
        name <- paste0(ldaPrefixes[[omic]], "B_vs_A_heatmap.png")
        dir.create(file.path(paths$publication_graphs_dir, "Heatmap"))
        writeLines("map", file.path(paths$publication_graphs_dir, "Heatmap", name))
        writeLines("x", file.path(paths$da_output_dir, "de_B-A_long_annot.xlsx"))
        expect_true(any(endsWith(ldaCopy(omic, paths), paste0("Publication_figures/Heatmap/", name))), info = omic)
        expect_null(workflowSummaryNotMadeText(paths, omic), info = omic)
        expect_true(file.path(paths$publication_graphs_dir, "Heatmap", name) %in% workflowDaCandidateFiles(paths, omic),
            info = omic)
    }
})

test_that("a picture cut by a full disk is named as not written and does not stay, in every omic", {
    skip_if_not_installed("ComplexHeatmap")
    real <- grDevices::dev.off
    for (prefix in ldaPrefixes) {
        graphs <- withr::local_tempdir()
        folder <- file.path(graphs, "Heatmap")
        # As on a nearly full disk: the device closes without an error and only the first half of the file is there.
        testthat::local_mocked_bindings(dev.off = function(which = grDevices::dev.cur()) {
            out <- real(which)
            for (file in list.files(folder, "[.](png|pdf)$", full.names = TRUE)) {
                writeBin(readBin(file, "raw", file.size(file) %/% 2), file)
            }
            out
        }, .package = "grDevices")
        seen <- ldaNotes()
        saveOmicDaHeatmap(ldaInput, list(current_heatmap_plot = ldaMap()), list(publication_graphs_dir = graphs),
            ldaDa(prefix))
        note <- paste(seen$notes, collapse = " ")
        expect_match(note, "was not saved completely", fixed = TRUE, info = prefix)
        expect_match(note, paste0(prefix, "B_vs_A_heatmap.png"), fixed = TRUE, info = prefix)
        expect_match(note, paste0(prefix, "B_vs_A_heatmap.pdf"), fixed = TRUE, info = prefix)
        expect_identical(list.files(folder, "[.](png|pdf)$"), character(), info = prefix)
        expect_true(length(list.files(folder, "_methods[.]md$")) == 1L, info = prefix)
    }
})
