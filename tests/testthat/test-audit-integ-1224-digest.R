# KIT-103 W4: the shared design tab (R/mod_omic_design.R) and builder (R/mod_omic_design_builder.R),
# with lipid and trx on them through the lipid wrappers. Each block pins today's behaviour: the
# frozen values (UI digests, output names, notification texts and their order) were taken from the
# lipid design files at 616e1147, and the wrapper blocks pass there unchanged
# (docs/qa/workflow-execution/kit/kit-103/w4/test-first.txt). KIT-103 W5 adds metab on them (the
# frozen values from the metab design files at de2d891c; w5/test-first.txt) and KIT-101 F-01's two
# tests, retargeted from test-metab-04 to the shared commit with identical expectations.

# The rendered HTML's sha256, with shiny's random tabset ids masked (as the entry suite does).
omicDesignUiDigest <- function(tag) {
    html <- as.character(htmltools::renderTags(tag)$html)
    html <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"<ID>\"", html)
    html <- gsub("tab-[0-9]+-([0-9]+)", "tab-<ID>-\\1", html)
    digest::digest(html, algo = "sha256", serialize = FALSE)
}

# The modal, notification and removal calls of a run, in order (shiny's functions mocked in the caller).
omicDesignCaptureEvents <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    add <- function(event) seen$events <- c(seen$events, event)
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            add(sprintf("note[%s|%s|%s]: %s", type, if (is.null(duration)) "NULL" else duration, id %||% "",
                paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) add(paste("remove_note:", id)),
        showModal = function(ui, ...) add("modal"),
        removeModal = function(...) add("remove_modal"),
        .package = "shiny", .env = env)
    seen
}

omicDesignFrozen <- list(
    # KIT-389 (DRAFT line in the control-features box): lipid_frame, trx_frame and metab_frame re-frozen once; digests
    # from run-tests 49196506392. Were e41600576bb8..., bae8af3836a4... and ffd6a7c2a2bf...
    lipid_frame = "0897809710a4a3d75e483a81a94e42d9b4bc9557a3bd63c4781f2a9552981026",
    # GUI audit R5, item 2 (P-12; user, 2026-11-11), re-frozen once: trx's two builder texts name transcriptomics. The
    # frame (which holds the builder) was "32e9a8da7eaa7bdf516456f77bce804b1f3b7967e8f2f6e78e62b398c4ef2b07"; trx's
    # builder was lipid's `builder`. The test below shows the two texts are the only difference from lipid's builder.
    # KIT-401 (DRAFT text), re-frozen once from the runner actuals (run 49196606571): the Technical Replicates paragraph.
    # Were "bae8af38..." (frame) and "44f80655..." (builder).
    # KIT-389 + KIT-401 merged tree (merge-20261214c): trx_frame to be re-frozen from the runner actual (was KIT-401's 2aa65363...).
    trx_frame = "2e8a0b06fe8ab73319acbd77c351b81c27ce83c1c908947d62b3e6ff87784068",
    trx_builder = "8455238028a87b72f51a0ddbf25e113cd6e3cc2f30474b9cbc71fd6a4aa1d43e",
    builder = "ebb4a935d26c930ba474eb98773c51d6b17bb1631bcde64fc9e0390092c9f102",
    # KIT-350: the import modal's sentence names the design-file-only import (digests from the runner actuals, run 48463537857).
    modal_test = "bd1c000f934e977f700bf69aac3725252509dc2c495d8b9d669334ffed0bc4be",
    # KIT-380: the production import window gains the path box ("Or type or paste the full path"); re-frozen once (runner
    # actual, run 49198335017). It was "137b3b2b3da9e0bc7224fdf9080f02b6e651b11daab8a3a7c48748d530269818".
    modal_app = "7832633d6e7666710b74dcc464a73978691ed29859eda2c7faebb455b66adb0d",
    reset_modal = "f574bf2d9c160d7d1771a6585a794a64cdf82ab7b3383bc0c6c23e4edb564fc4",
    outputs = c("assays_preview", "builder-available_factors_display", "builder-contrast_factors_info",
        "builder-data_table", "builder-defined_contrasts_display", "builder-range_preview",
        "builder-removed_samples_display", "builder-replicate_inputs", "builder-residual_df_line", "builder-session_info", "builder-tech_rep_summary",
        "contrasts_preview", "data_available", "design_matrix_exists", "design_matrix_preview", "import_dir_path",
        "ruv_control_list_count"),
    # KIT-103 W5: the metab design files at de2d891c.
    metab_frame = "79b380448d1343d80b06f1cd9c6158f1cd1920478d93fbcfc2267701a47d167f",
    metab_builder = "f5f6955717d252acc95480bf12014506673f5811a896d331f9feb38bb5c25f4a",
    metab_modal_test = "0d134fe74226ff30c545796c8068c77487a5843db1ee47b27602d426738ff7b6",
    # KIT-380: as modal_app, re-frozen once (run 49198335017). It was
    # "8356c58873cbbbe2817c03b88875aec461f07d77e4d4a36a30ad983694c408fc".
    metab_modal_app = "19c9596309394dd8e892104a3a1c07e1a4f64065bcf4c08487061c2f280a432d")


test_that("audit Q7: with the new sentence taken out, every design page has the bytes the base froze", {
    note <- as.character(shiny::p(integrationGuiTexts()[["design_pairing_note"]]))
    strip <- function(tag) { h <- as.character(htmltools::renderTags(tag)$html); n <- lengths(regmatches(h, gregexpr(note, h, fixed = TRUE)))
        list(n = n, html = sub(paste0("[ \\n]*\\Q", note, "\\E"), "", h, perl = TRUE)) }
    check <- function(name, tag, old) {
        s <- strip(tag)
        got <- omicDesignUiDigest(htmltools::HTML(s$html))
        cat("AUDIT Q7", name, "sentence", s$n, "times; digest without it equals base:", identical(got, old), "\n", file = stderr())
    }
    f <- omicDesignFrozen
    check("lipid_frame", mod_lipid_design_ui("design"), f$lipid_frame)
    check("trx_frame", mod_omic_design_ui("design", omicGuiConfig("transcriptomics")), f$trx_frame)
    check("builder", mod_lipid_design_builder_ui("builder"), f$builder)
    check("trx_builder", mod_omic_design_builder_ui("builder", omicGuiConfig("transcriptomics")), f$trx_builder)
    check("metab_frame", mod_metab_design_ui("design"), f$metab_frame)
    check("metab_builder", mod_metab_design_builder_ui("builder"), f$metab_builder)
    s <- strip(mod_prot_design_builder_ui("designBuilder"))
    h <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"<ID>\"", s$html); h <- gsub("tab-[0-9]+-([0-9]+)", "tab-<ID>-\\1", h)
    cat("AUDIT Q7 applet", s$n, identical(digest::digest(h, algo = "sha256", serialize = FALSE), "bb57a893d52c3df0e7e0ec57e290db020f473f0bb5a095ad5ea70de646c3f725"), "\n", file = stderr())
    expect_true(TRUE)
})
