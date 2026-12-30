# KIT-106 W1: the DA tab through its public entry points, written before the shared DA frame
# (R/mod_omic_da.R, R/mod_omic_da_panels.R; W3 to W5) and the core moves (W2) exist, and frozen on the
# start commit (b75561de; docs/qa/workflow-execution/kit/kit-106/w1/test-first.txt).
#   (a) Identity: the four DA UIs' HTML digests (the `checked` attribute of `volcano_interactive` masked:
#       D3 pins it separately) and their namespaced input and output ids, test ids, tab titles, labels,
#       help texts, choice lists and defaults (`volcano_interactive`'s left out).
#   (b) Server captures, in process, through `mod_{lipid,metab,prot}_da_server` and the trx mount
#       (`mod_omic_da_server` under the trx configuration; KIT-109) in `testServer`, on the MCI fixtures: lipid
#       MCI-022 (helper-module-ci-lipid-da.R), metab MCI-016, trx MCI-030/031
#       (`module_ci_trx_project(module_ci_trx_corpus())`, the normalisation run first on the same
#       session) and proteomics MCI-009 (helper-module-ci-prot-da.R; its object on a DIA owner, opened
#       through the tab selection, and its session payload as the legacy export that owner adopts on the
#       load). Cases: the load (success, a missing file, an assay mismatch or reorder); the run
#       (success, no data, no contrasts, an invalid preflight); every selector after completion
#       (contrast, assay, the heatmap's controls with each tree-cut method, the table's significance and
#       row limit); Save Heatmap; the download. Proteomics' renders are also read with the interactive
#       volcano box unticked and ticked (its render reads no box today), with its label inputs and
#       dendrogram switch.
#   The buses are the MCI fixtures': an environment for lipid, metab and trx (an output that reads only
#   the bus, such as `contrasts_display` or trx's `formula_display`, is computed once per session), and
#   reactive values for proteomics. The entry lanes hold the reactive bus.
#   (b-managed) Lipid, metab and trx with `omicsManagedChainMocks`: the worker's operations in order,
#       the notifications, `tab_status` and the rows' digest. The volcano page is never requested.
#   (c) The per-omic differences (design D7) recorded as today's behaviour: the refusal order, the
#       assay check's rule and text, the table filter on "Combined", a long table without
#       `friendly_name`, and (its own block: D2 changes it) the value each server returns.
# Captured after each step: the registered output names and each value as the entry suite reads it
# (`guiEntryOutputValue`; `volcano_glimma` is not read for lipid, metab and trx), each plot and table
# the renders built (the kernel's name, its scalar arguments and a digest of its data), the
# notifications (type, duration, id and message; each removal), `tab_status`, the history and the
# state digests, the tab's reactive values (names and a reference description, never content), the
# rows the tab holds (a digest of each long table; proteomics' manifest without its store source),
# the files under the project (table digests) and the selector updates.
# MULTISCHOLAR_KIT106_W1_DUMP=<file> writes the captures as R code (how the frozen values were made;
# two dumps in separate processes were byte-identical before they were pasted).

omicDaW1Sha <- function(x) digest::digest(serialize(x, NULL, version = 3L), algo = "sha256", serialize = FALSE)

#' Where MULTISCHOLAR_KIT106_W1_DUMP points, or NULL.
omicDaW1DumpPath <- function() {
    path <- Sys.getenv("MULTISCHOLAR_KIT106_W1_DUMP")
    if (nzchar(path)) path else NULL
}

#' R code for a capture (lists, named vectors and scalars): a list's elements one per line, a long
#' vector's packed into lines, indented (test-trx-norm-module.R's `trxNormW1Code`).
omicDaW1Code <- function(x, indent = 0L) {
    pad <- strrep(" ", indent + 4L)
    label <- function(names, i) {
        if (is.null(names) || !nzchar(names[[i]])) return("")
        paste0(if (make.names(names[[i]]) == names[[i]]) names[[i]] else paste0("`", names[[i]], "`"), " = ")
    }
    if (is.list(x)) {
        if (length(x) == 0L) return("list()")
        items <- vapply(seq_along(x), function(i) paste0(pad, label(names(x), i), omicDaW1Code(x[[i]], indent + 4L)), "")
        return(paste0("list(\n", paste(items, collapse = ",\n"), ")"))
    }
    if (is.null(x)) return("NULL")
    scalar <- function(value) deparse(value, control = c("keepNA", "keepInteger"), width.cutoff = 500L)
    if (length(x) == 0L) return(if (is.null(names(x))) scalar(x) else sprintf("stats::setNames(%s, character())", scalar(unname(x))))
    if (length(x) == 1L && is.null(names(x))) return(scalar(x))
    items <- paste0(vapply(seq_along(x), function(i) paste0(label(names(x), i), scalar(unname(x[[i]]))), ""), ",")
    items[[length(items)]] <- sub(",$", ")", items[[length(items)]])
    if (sum(nchar(items) + 1L) + indent < 90L) return(paste0("c(", paste(items, collapse = " ")))
    lines <- character()
    for (item in items) {
        last <- length(lines)
        if (last && nchar(lines[[last]]) + nchar(item) < 110L) {
            lines[[last]] <- paste(lines[[last]], item)
        } else {
            lines <- c(lines, paste0(pad, item))
        }
    }
    paste0("c(\n", paste(lines, collapse = "\n"))
}

#' Append `name <- <value>` to the dump file.
omicDaW1Dump <- function(name, value) {
    cat(sprintf("%s <- %s\n\n", name, omicDaW1Code(value)), file = omicDaW1DumpPath(), append = TRUE)
}

# ------------------------------------------------------------------------------------------------
# (a) Identity: the four DA UIs, frozen at b75561de.
# ------------------------------------------------------------------------------------------------

#' The four DA UIs, as the shell mounts them (mod_omic_workflow.R:221-246).
omicDaW1Uis <- function() {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    list(lipid = mod_lipid_da_ui("de"), metab = mod_metab_da_ui("de"),
        trx = mod_omic_da_ui("de", omicGuiConfig("transcriptomics")$da), prot = mod_prot_da_ui("differential_expression"))
}

#' The rendered HTML with shiny's random tabset ids masked, and the `checked` attribute of the
#' interactive volcano's box removed (D3: its default changes and is pinned by W3 to W5).
omicDaW1Html <- function(ui) {
    html <- as.character(htmltools::renderTags(ui)$html)
    html <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"ID\"", html)
    html <- gsub("tab-[0-9]+-([0-9]+)", "tab-ID-\\1", html)
    gsub("(<input id=\"[^\"]*-volcano_interactive\"[^>]*?) checked=\"checked\"", "\\1", html)
}

#' One DA UI's HTML digest and its parts: inputs (every namespaced `id` that is not an output, a
#' label or a tab pane), outputs, `data-testid` values, tab titles in order, each label's text by its
#' input, the help texts in order, each select's choices (`value=text`, the selected one marked) and
#' the inputs' defaults (the textarea's value too; the interactive volcano's box left out).
omicDaW1UiParts <- function(ui) {
    html <- omicDaW1Html(ui)
    tags <- regmatches(html, gregexpr("<[a-zA-Z][^>]*>", html))[[1L]]
    attr_of <- function(name) vapply(tags, function(tag) {
        m <- regmatches(tag, regexec(sprintf("[[:space:]]%s=\"([^\"]*)\"", name), tag))[[1L]]
        if (length(m)) m[[2L]] else NA_character_
    }, "", USE.NAMES = FALSE)
    ids <- attr_of("id")
    classes <- attr_of("class")
    is_output <- !is.na(ids) & grepl("(^| )(shiny-[a-z]+-output|html-widget-output)( |$)", classes)
    inputs <- ids[!is.na(ids) & !is_output & !grepl("-label$", ids) & !startsWith(ids, "tab-ID-")]
    labels <- regmatches(html, gregexpr("<label[^>]*for=\"[^\"]+\"[^>]*>[^<]*</label>", html))[[1L]]
    label_text <- stats::setNames(sub("^<label[^>]*>([^<]*)</label>$", "\\1", labels),
        sub("^.*for=\"([^\"]+)\".*$", "\\1", labels))
    boxes <- regmatches(html, gregexpr("<input id=\"[^\"]+\" type=\"checkbox\"[^>]*/>[[:space:]]*<span>[^<]*</span>", html))[[1L]]
    box_text <- stats::setNames(sub("^.*<span>([^<]*)</span>$", "\\1", boxes), sub("^<input id=\"([^\"]+)\".*$", "\\1", boxes))
    help <- regmatches(html, gregexpr("<span class=\"help-block\">[^<]*</span>", html))[[1L]]
    selects <- regmatches(html, gregexpr("(?s)<select id=\"[^\"]+\"[^>]*>.*?</select>", html, perl = TRUE))[[1L]]
    choices <- lapply(stats::setNames(selects, sub("^<select id=\"([^\"]+)\".*$", "\\1", selects)), function(select) {
        options <- regmatches(select, gregexpr("<option value=\"[^\"]*\"( selected)?>[^<]*</option>", select))[[1L]]
        sub("^<option value=\"([^\"]*)\"( selected)?>([^<]*)</option>$", "\\1=\\3\\2", options)
    })
    defaults <- omicsUiInputDefaults(ui)
    areas <- regmatches(html, gregexpr("<textarea id=\"[^\"]+\"[^>]*>[^<]*</textarea>", html))[[1L]]
    defaults[sub("^<textarea id=\"([^\"]+)\".*$", "\\1", areas)] <- as.list(sub("^.*>([^<]*)</textarea>$", "\\1", areas))
    defaults <- defaults[!endsWith(names(defaults), "-volcano_interactive")]
    defaults <- vapply(defaults[order(names(defaults))], function(value) paste(format(value), collapse = ","), "")
    list(html = digest::digest(html, algo = "sha256", serialize = FALSE), inputs = sort(unique(inputs)),
        outputs = sort(unique(ids[is_output])), testids = sort(unique(stats::na.omit(attr_of("data-testid")))),
        tabs = attr_of("data-value")[grepl("data-toggle=\"tab\"", tags)],
        labels = c(label_text, box_text)[order(names(c(label_text, box_text)))],
        help = sub("^<span class=\"help-block\">([^<]*)</span>$", "\\1", help),
        choices = if (length(choices)) choices[order(names(choices))] else list(),
        defaults = defaults)
}

# OMIC_DA_FROZEN_UI_START
omicDaW1FrozenUi <- list(
    lipid = list(
        html = "d7490f320ff9274a1a6c750f2275cb29ed3829d793dba4d3393b87442ad8d259",
        inputs = c(
            "de-da_q_val_thresh", "de-da_results_tabs", "de-da_significance_method", "de-download_da_results",
            "de-formula_string", "de-heatmap_assay", "de-heatmap_cluster_method", "de-heatmap_clustering",
            "de-heatmap_color_scheme", "de-heatmap_container", "de-heatmap_contrast", "de-heatmap_cut_height",
            "de-heatmap_distance_method", "de-heatmap_min_cluster_size", "de-heatmap_n_clusters",
            "de-heatmap_scaling", "de-heatmap_show_labels", "de-heatmap_top_n", "de-heatmap_tree_cut_method",
            "de-load_filtered_session", "de-run_da_analysis", "de-save_heatmap",
            "de-session_archive_standard", "de-session_archive_standard_progress", "de-table_assay",
            "de-table_contrast", "de-table_max_rows", "de-table_significance", "de-treat_lfc_cutoff",
            "de-volcano_assay", "de-volcano_contrast", "de-volcano_glimma_container",
            "de-volcano_interactive"),
        outputs = c(
            "de-cluster_summary", "de-contrasts_display", "de-da_residual_df_lines", "de-da_results_table",
            "de-da_status", "de-da_summary_stats", "de-heatmap_manual_save_warning", "de-heatmap_plot",
            "de-ruv_association_warning", "de-volcano_glimma", "de-volcano_static"),
        testids = c(
            "lipid-da-download", "lipid-da-load-session", "lipid-da-results-tabs", "lipid-da-run"),
        tabs = c("Volcano Plot", "Heatmap", "Differential abundance results"),
        labels = c(
            `de-da_q_val_thresh` = "FDR threshold:", `de-da_significance_method` = "Decide significance by:",
            `de-formula_string` = "Model Formula:", `de-heatmap_assay` = "Select Assay:",
            `de-heatmap_cluster_method` = "Clustering Method:", `de-heatmap_clustering` = "Apply Clustering:",
            `de-heatmap_color_scheme` = "Colour Scheme:", `de-heatmap_contrast` = "Select Contrast:",
            `de-heatmap_cut_height` = "Cut Height:", `de-heatmap_distance_method` = "Distance Metric:",
            `de-heatmap_min_cluster_size` = "Min Cluster Size:",
            `de-heatmap_n_clusters` = "Number of Clusters:", `de-heatmap_scaling` = "Data Scaling:",
            `de-heatmap_show_labels` = "Show Lipid Labels", `de-heatmap_top_n` = "Top N Lipids:",
            `de-heatmap_tree_cut_method` = "Tree Cutting:",
            `de-session_archive_standard` = "Saved session (optional):", `de-table_assay` = "Select Assay:",
            `de-table_contrast` = "Select Contrast:", `de-table_max_rows` = "Max Rows:",
            `de-table_significance` = "Show:", `de-treat_lfc_cutoff` = "Log Fold-Change Cutoff:",
            `de-volcano_assay` = "Select Assay:", `de-volcano_contrast` = "Select Contrast:",
            `de-volcano_interactive` = "Interactive Plot (Glimma)"),
        help = c(
            "Model formula from your design, if one was saved.",
            "Both columns are always reported. Storey's q-value can call more features than the Benjamini-Hochberg adjusted p-value when many features change.",
            "Contrasts defined in design matrix",
            "Without a choice, the last session exported in this project is loaded.",
            "Only needed to continue an analysis you saved earlier."),
        choices = list(
            `de-da_significance_method` = c("bh=Benjamini-Hochberg adjusted p-value selected", "storey=Storey q-value"),
            `de-heatmap_assay` = "Combined=Combined selected",
            `de-heatmap_cluster_method` = c(
                "ward.D2=Ward (minimum variance) selected", "ward.D=Ward (original)",
                "complete=Complete linkage", "single=Single linkage", "average=Average linkage",
                "mcquitty=McQuitty (WPGMA)"),
            `de-heatmap_clustering` = c(
                "both=Both rows &amp; columns selected", "row=Rows only", "column=Columns only", "none=None"),
            `de-heatmap_color_scheme` = c(
                "RdBu=Red-Blue selected", "RdYlBu=Red-Yellow-Blue", "coolwarm=Blue-White-Red",
                "viridis=Viridis", "plasma=Plasma", "inferno=Inferno"),
            `de-heatmap_contrast` = character(0),
            `de-heatmap_distance_method` = c(
                "euclidean=Euclidean selected", "manhattan=Manhattan", "pearson=Pearson correlation",
                "spearman=Spearman correlation", "maximum=Maximum"),
            `de-heatmap_scaling` = c(
                "row=Row (lipid) scaling selected", "column=Column (sample) scaling", "both=Both",
                "none=None"),
            `de-heatmap_tree_cut_method` = c(
                "none=None selected", "k_clusters=K Clusters", "height_cutoff=Height Cutoff",
                "dynamic=Dynamic"),
            `de-table_assay` = "All=All selected",
            `de-table_contrast` = character(0),
            `de-table_significance` = c(
                "all=All Results", "significant=Significant Only selected", "up=Up-regulated",
                "down=Down-regulated"),
            `de-volcano_assay` = "Combined=Combined selected",
            `de-volcano_contrast` = character(0)),
        defaults = c(
            `de-da_q_val_thresh` = "0.05", `de-da_significance_method` = "bh",
            `de-formula_string` = "~ 0 + group", `de-heatmap_assay` = "Combined",
            `de-heatmap_cluster_method` = "ward.D2", `de-heatmap_clustering` = "both",
            `de-heatmap_color_scheme` = "RdBu", `de-heatmap_cut_height` = "10",
            `de-heatmap_distance_method` = "euclidean", `de-heatmap_min_cluster_size` = "5",
            `de-heatmap_n_clusters` = "4", `de-heatmap_scaling` = "row", `de-heatmap_show_labels` = "FALSE",
            `de-heatmap_top_n` = "50", `de-heatmap_tree_cut_method` = "none", `de-table_assay` = "All",
            `de-table_max_rows` = "1000", `de-table_significance` = "significant",
            `de-treat_lfc_cutoff` = "0", `de-volcano_assay` = "Combined")),
    metab = list(
        html = "751a5471633b2fba9a02066a00a1584886979962087ab45cd7daf115f1a7b861",
        inputs = c(
            "de-da_q_val_thresh", "de-da_results_tabs", "de-da_significance_method", "de-download_da_results",
            "de-formula_string", "de-heatmap_assay", "de-heatmap_cluster_method", "de-heatmap_clustering",
            "de-heatmap_color_scheme", "de-heatmap_container", "de-heatmap_contrast", "de-heatmap_cut_height",
            "de-heatmap_distance_method", "de-heatmap_min_cluster_size", "de-heatmap_n_clusters",
            "de-heatmap_scaling", "de-heatmap_show_labels", "de-heatmap_top_n", "de-heatmap_tree_cut_method",
            "de-load_filtered_session", "de-run_da_analysis", "de-save_heatmap",
            "de-session_archive_standard", "de-session_archive_standard_progress", "de-table_assay",
            "de-table_contrast", "de-table_max_rows", "de-table_significance", "de-treat_lfc_cutoff",
            "de-volcano_assay", "de-volcano_contrast", "de-volcano_glimma_container",
            "de-volcano_interactive"),
        outputs = c(
            "de-cluster_summary", "de-contrasts_display", "de-da_residual_df_lines", "de-da_results_table",
            "de-da_status", "de-da_summary_stats", "de-heatmap_manual_save_warning", "de-heatmap_plot",
            "de-ruv_association_warning", "de-volcano_glimma", "de-volcano_static"),
        testids = c(
            "metab-da-download", "metab-da-load-session", "metab-da-results-tabs", "metab-da-run"),
        tabs = c("Volcano Plot", "Heatmap", "Differential abundance results"),
        labels = c(
            `de-da_q_val_thresh` = "FDR threshold:", `de-da_significance_method` = "Decide significance by:",
            `de-formula_string` = "Model Formula:", `de-heatmap_assay` = "Select Assay:",
            `de-heatmap_cluster_method` = "Clustering Method:", `de-heatmap_clustering` = "Apply Clustering:",
            `de-heatmap_color_scheme` = "Colour Scheme:", `de-heatmap_contrast` = "Select Contrast:",
            `de-heatmap_cut_height` = "Cut Height:", `de-heatmap_distance_method` = "Distance Metric:",
            `de-heatmap_min_cluster_size` = "Min Cluster Size:",
            `de-heatmap_n_clusters` = "Number of Clusters:", `de-heatmap_scaling` = "Data Scaling:",
            `de-heatmap_show_labels` = "Show Metabolite Labels", `de-heatmap_top_n` = "Top N Metabolites:",
            `de-heatmap_tree_cut_method` = "Tree Cutting:",
            `de-session_archive_standard` = "Saved session (optional):", `de-table_assay` = "Select Assay:",
            `de-table_contrast` = "Select Contrast:", `de-table_max_rows` = "Max Rows:",
            `de-table_significance` = "Show:", `de-treat_lfc_cutoff` = "Log Fold-Change Cutoff:",
            `de-volcano_assay` = "Select Assay:", `de-volcano_contrast` = "Select Contrast:",
            `de-volcano_interactive` = "Interactive Plot (Glimma)"),
        help = c(
            "Model formula from your design, if one was saved.",
            "Both columns are always reported. Storey's q-value can call more features than the Benjamini-Hochberg adjusted p-value when many features change.",
            "Contrasts defined in design matrix",
            "Without a choice, the last session exported in this project is loaded.",
            "Only needed to continue an analysis you saved earlier."),
        choices = list(
            `de-da_significance_method` = c("bh=Benjamini-Hochberg adjusted p-value selected", "storey=Storey q-value"),
            `de-heatmap_assay` = "Combined=Combined selected",
            `de-heatmap_cluster_method` = c(
                "ward.D2=Ward (minimum variance) selected", "ward.D=Ward (original)",
                "complete=Complete linkage", "single=Single linkage", "average=Average linkage",
                "mcquitty=McQuitty (WPGMA)"),
            `de-heatmap_clustering` = c(
                "both=Both rows &amp; columns selected", "row=Rows only", "column=Columns only", "none=None"),
            `de-heatmap_color_scheme` = c(
                "RdBu=Red-Blue selected", "RdYlBu=Red-Yellow-Blue", "coolwarm=Blue-White-Red",
                "viridis=Viridis", "plasma=Plasma", "inferno=Inferno"),
            `de-heatmap_contrast` = character(0),
            `de-heatmap_distance_method` = c(
                "euclidean=Euclidean selected", "manhattan=Manhattan", "pearson=Pearson correlation",
                "spearman=Spearman correlation", "maximum=Maximum"),
            `de-heatmap_scaling` = c(
                "row=Row (metabolite) scaling selected", "column=Column (sample) scaling", "both=Both",
                "none=None"),
            `de-heatmap_tree_cut_method` = c(
                "none=None selected", "k_clusters=K Clusters", "height_cutoff=Height Cutoff",
                "dynamic=Dynamic"),
            `de-table_assay` = "All=All selected",
            `de-table_contrast` = character(0),
            `de-table_significance` = c(
                "all=All Results", "significant=Significant Only selected", "up=Up-regulated",
                "down=Down-regulated"),
            `de-volcano_assay` = "Combined=Combined selected",
            `de-volcano_contrast` = character(0)),
        defaults = c(
            `de-da_q_val_thresh` = "0.05", `de-da_significance_method` = "bh",
            `de-formula_string` = "~ 0 + group", `de-heatmap_assay` = "Combined",
            `de-heatmap_cluster_method` = "ward.D2", `de-heatmap_clustering` = "both",
            `de-heatmap_color_scheme` = "RdBu", `de-heatmap_cut_height` = "10",
            `de-heatmap_distance_method` = "euclidean", `de-heatmap_min_cluster_size` = "5",
            `de-heatmap_n_clusters` = "4", `de-heatmap_scaling` = "row", `de-heatmap_show_labels` = "FALSE",
            `de-heatmap_top_n` = "50", `de-heatmap_tree_cut_method` = "none", `de-table_assay` = "All",
            `de-table_max_rows` = "1000", `de-table_significance` = "significant",
            `de-treat_lfc_cutoff` = "0", `de-volcano_assay` = "Combined")),
    trx = list(
        html = "4280212ea37eb340c12ed2b34bdf0ec8e03e797ce4c146184ed6c8597deafd99",
        inputs = c(
            "de-da_q_val_thresh", "de-da_results_tabs", "de-da_test", "de-download_da_results",
            "de-load_filtered_session", "de-run_da_analysis", "de-session_archive_standard",
            "de-session_archive_standard_progress", "de-table_assay", "de-table_contrast",
            "de-table_max_rows", "de-table_significance", "de-treat_lfc_cutoff", "de-volcano_assay",
            "de-volcano_contrast", "de-volcano_glimma_container", "de-volcano_interactive"),
        outputs = c(
            "de-contrasts_display", "de-da_residual_df_lines", "de-da_results_table", "de-da_status",
            "de-da_summary_stats", "de-da_test_notice", "de-formula_display", "de-ruv_association_warning",
            "de-volcano_glimma", "de-volcano_static"),
        testids = c("trx-da-download", "trx-da-load-session", "trx-da-results-tabs", "trx-da-run"),
        tabs = c("Volcano Plot", "Results Table"),
        labels = c(
            `de-da_q_val_thresh` = "FDR (BH) threshold:", `de-da_test` = "Test:",
            `de-session_archive_standard` = "Saved session (optional):", `de-table_assay` = "Select Assay:",
            `de-table_contrast` = "Select Contrast:", `de-table_max_rows` = "Max Rows:",
            `de-table_significance` = "Show:",
            `de-treat_lfc_cutoff` = "Fold-change line (display only; no test):",
            `de-volcano_assay` = "Select Assay:", `de-volcano_contrast` = "Select Contrast:",
            `de-volcano_interactive` = "Interactive Plot (Glimma)"),
        help = c(
            "\n        Each gene's counts are compared between your groups with the test you choose (the app pre-selects one for your design and says why), and the\n        false discovery rate is adjusted by the Benjamini-Hochberg method. The model has one average per group, plus the\n        unwanted factors from the normalisation when it added them, and the batch when your design adjusts for one.\n        No test is applied to the size of the fold change.\n      ",
            "edgeR quasi-likelihood F-test (pre-selected when a comparison has fewer than 20 samples in its smaller group). Models the read counts with a negative binomial distribution. Suited to studies with few samples per group. Limit: when groups are large, one sample with a very large count in a gene can produce a false result for that gene. In a first check of 100 shuffles, on a study of 100 patients (50 per group) with the group labels shuffled, this test reported at least one gene in 83 of 100 shuffles; about 5 of 100 are expected.",
            "limma-voom (pre-selected when every comparison has 20 or more samples in its smaller group and the model has a batch or unwanted factors, or a comparison is not a plain difference between two groups). Analyses log2 counts per million and gives each observation a weight according to how precise it is expected to be. A single extreme count has less influence. Accepts the same designs as the test above. In the same first check, which used groups only and no adjustment for batch or unwanted variation, it reported at least one gene in 2 of 100 shuffles. How many true differences it finds on such data has not been measured here, and no error or detection rate was measured when batch or unwanted-variation terms are in the model.",
            "Wilcoxon rank-sum test (pre-selected when every comparison has 20 or more samples in its smaller group, every comparison is a plain difference between two groups, and the model has no batch or unwanted factor). Compares the ranks of the normalised counts between two groups and assumes nothing about their distribution. Available for a comparison that is a plain difference between two groups (one group minus another) with at least 8 samples each (in a study with more groups, for any pair of them) and no adjustment for batch or unwanted variation, because it cannot include them. With few samples it cannot reach small p-values (with 8 per group the smallest possible p-value is about 0.0009). The fold change shown is the difference between the two groups' average log2 counts per million. In the first check on shuffled labels (groups only, no adjustment) it reported at least one gene in 2 of 100 shuffles.",
            "Contrasts defined in design matrix",
            "Without a choice, the last session exported in this project is loaded.",
            "Only needed to continue an analysis you saved earlier."),
        choices = list(
            `de-da_test` = c(
                "edgeR_QL=edgeR quasi-likelihood F-test selected", "limma_voom=limma-voom",
                "wilcoxon=Wilcoxon rank-sum test"),
            `de-table_assay` = "All=All selected",
            `de-table_contrast` = character(0),
            `de-table_significance` = c(
                "all=All Results", "significant=Significant Only selected", "up=Up-regulated",
                "down=Down-regulated"),
            `de-volcano_assay` = "Combined=Combined selected",
            `de-volcano_contrast` = character(0)),
        defaults = c(
            `de-da_q_val_thresh` = "0.05", `de-da_test` = "edgeR_QL", `de-table_assay` = "All",
            `de-table_max_rows` = "1000", `de-table_significance` = "significant",
            `de-treat_lfc_cutoff` = "0", `de-volcano_assay` = "Combined")),
    prot = list(
        html = "8e6e6c646578109b174df751ef5a68ecf2db3c3d57e3a0d9d516c382f181c84f",
        inputs = c(
            "differential_expression-da_q_val_thresh", "differential_expression-da_results_tabs",
            "differential_expression-da_significance_method", "differential_expression-download_da_results",
            "differential_expression-formula_string", "differential_expression-heatmap_cluster_method",
            "differential_expression-heatmap_clustering", "differential_expression-heatmap_color_scheme",
            "differential_expression-heatmap_container", "differential_expression-heatmap_contrast",
            "differential_expression-heatmap_cut_height", "differential_expression-heatmap_distance_method",
            "differential_expression-heatmap_min_cluster_size", "differential_expression-heatmap_n_clusters",
            "differential_expression-heatmap_scaling", "differential_expression-heatmap_show_dendro",
            "differential_expression-heatmap_show_labels", "differential_expression-heatmap_top_n",
            "differential_expression-heatmap_tree_cut_method",
            "differential_expression-load_filtered_session", "differential_expression-run_da_analysis",
            "differential_expression-save_heatmap", "differential_expression-session_archive_standard",
            "differential_expression-session_archive_standard_progress",
            "differential_expression-table_contrast", "differential_expression-table_max_rows",
            "differential_expression-table_significance", "differential_expression-treat_lfc_cutoff",
            "differential_expression-volcano_contrast", "differential_expression-volcano_glimma_container",
            "differential_expression-volcano_interactive", "differential_expression-volcano_label_top_n",
            "differential_expression-volcano_show_labels"),
        outputs = c(
            "differential_expression-cluster_summary", "differential_expression-contrasts_display",
            "differential_expression-da_residual_df_lines", "differential_expression-da_results_table",
            "differential_expression-da_status", "differential_expression-da_summary_stats",
            "differential_expression-heatmap_plot", "differential_expression-ruv_association_warning",
            "differential_expression-volcano_glimma", "differential_expression-volcano_plot_static"),
        testids = c(
            "prot-da-download", "prot-da-load-session", "prot-da-results-tabs", "prot-da-run"),
        tabs = c("Volcano Plot", "Heatmap", "Differential abundance results"),
        labels = c(
            `differential_expression-da_q_val_thresh` = "FDR threshold:",
            `differential_expression-da_significance_method` = "Decide significance by:",
            `differential_expression-formula_string` = "Model Formula:",
            `differential_expression-heatmap_cluster_method` = "Clustering Method:",
            `differential_expression-heatmap_clustering` = "Apply Clustering:",
            `differential_expression-heatmap_color_scheme` = "Colour Scheme:",
            `differential_expression-heatmap_contrast` = "Select Contrast:",
            `differential_expression-heatmap_cut_height` = "Cut Height:",
            `differential_expression-heatmap_distance_method` = "Distance Metric:",
            `differential_expression-heatmap_min_cluster_size` = "Min Cluster Size:",
            `differential_expression-heatmap_n_clusters` = "Number of Clusters:",
            `differential_expression-heatmap_scaling` = "Data Scaling:",
            `differential_expression-heatmap_show_dendro` = "Show Dendrogram",
            `differential_expression-heatmap_show_labels` = "Show Gene Labels",
            `differential_expression-heatmap_top_n` = "Top N Genes:",
            `differential_expression-heatmap_tree_cut_method` = "Tree Cutting:",
            `differential_expression-session_archive_standard` = "Saved session (optional):",
            `differential_expression-table_contrast` = "Select Contrast:",
            `differential_expression-table_max_rows` = "Rows per page:",
            `differential_expression-table_significance` = "Show:",
            `differential_expression-treat_lfc_cutoff` = "Log Fold-Change Cutoff:",
            `differential_expression-volcano_contrast` = "Select Contrast:",
            `differential_expression-volcano_interactive` = "Interactive Plot (Glimma)",
            `differential_expression-volcano_label_top_n` = "Number of Labels:",
            `differential_expression-volcano_show_labels` = "Label Top Proteins"),
        help = c(
            "Model formula from your design, if one was saved.",
            "Both columns are always reported. Storey's q-value can call more features than the Benjamini-Hochberg adjusted p-value when many features change.",
            "Contrasts defined in design matrix",
            "Load the latest session, a portable native DIA archive, or a historical RDS session."),
        choices = list(
            `differential_expression-da_significance_method` = c("bh=Benjamini-Hochberg adjusted p-value selected", "storey=Storey q-value"),
            `differential_expression-heatmap_cluster_method` = c(
                "ward.D2=Ward (minimum variance) selected", "ward.D=Ward (original)",
                "complete=Complete linkage", "single=Single linkage", "average=Average linkage",
                "mcquitty=McQuitty (WPGMA)", "median=Median (WPGMC)", "centroid=Centroid (UPGMC)"),
            `differential_expression-heatmap_clustering` = c(
                "both=Both rows &amp; columns selected", "row=Rows only", "column=Columns only", "none=None"),
            `differential_expression-heatmap_color_scheme` = c(
                "RdBu=Red-Blue selected", "RdYlBu=Red-Yellow-Blue", "coolwarm=Blue-White-Red",
                "viridis=Viridis", "plasma=Plasma", "inferno=Inferno"),
            `differential_expression-heatmap_contrast` = character(0),
            `differential_expression-heatmap_distance_method` = c(
                "euclidean=Euclidean selected", "manhattan=Manhattan", "pearson=Pearson correlation",
                "spearman=Spearman correlation", "maximum=Maximum", "canberra=Canberra", "binary=Binary",
                "minkowski=Minkowski"),
            `differential_expression-heatmap_scaling` = c(
                "row=Row (gene) scaling selected", "column=Column (sample) scaling", "both=Both", "none=None"),
            `differential_expression-heatmap_tree_cut_method` = c(
                "k_clusters=Number of clusters selected", "height_cutoff=Height cutoff",
                "dynamic=Dynamic tree cutting", "none=No cutting"),
            `differential_expression-table_contrast` = character(0),
            `differential_expression-table_significance` = c(
                "all=All Results", "significant=Significant Only selected", "up=Up-regulated",
                "down=Down-regulated"),
            `differential_expression-volcano_contrast` = character(0)),
        defaults = c(
            `differential_expression-da_q_val_thresh` = "0.05",
            `differential_expression-da_significance_method` = "bh",
            `differential_expression-formula_string` = "~ 0 + group",
            `differential_expression-heatmap_cluster_method` = "ward.D2",
            `differential_expression-heatmap_clustering` = "both",
            `differential_expression-heatmap_color_scheme` = "RdBu",
            `differential_expression-heatmap_cut_height` = "0.5",
            `differential_expression-heatmap_distance_method` = "euclidean",
            `differential_expression-heatmap_min_cluster_size` = "3",
            `differential_expression-heatmap_n_clusters` = "4",
            `differential_expression-heatmap_scaling` = "row",
            `differential_expression-heatmap_show_dendro` = "TRUE",
            `differential_expression-heatmap_show_labels` = "FALSE",
            `differential_expression-heatmap_top_n` = "50",
            `differential_expression-heatmap_tree_cut_method` = "k_clusters",
            `differential_expression-table_max_rows` = "1000",
            `differential_expression-table_significance` = "significant",
            `differential_expression-treat_lfc_cutoff` = "0",
            `differential_expression-volcano_label_top_n` = "10",
            `differential_expression-volcano_show_labels` = "TRUE")))
# OMIC_DA_FROZEN_UI_END

test_that("(a) the lipid, metab, trx-profile and proteomics DA UIs keep their HTML, ids, test ids, tab titles, labels, choices and defaults", {
    actual <- lapply(omicDaW1Uis(), omicDaW1UiParts)
    if (!is.null(omicDaW1DumpPath())) omicDaW1Dump("omicDaW1FrozenUi", actual)
    expect_named(actual, names(omicDaW1FrozenUi))
    for (omic in names(omicDaW1FrozenUi)) {
        for (part in names(omicDaW1FrozenUi[[omic]])) {
            expect_identical(actual[[omic]][[part]], omicDaW1FrozenUi[[omic]][[part]], info = paste(omic, part))
        }
    }
})

# ------------------------------------------------------------------------------------------------
# (b), (b-managed) and (c): the servers, driven in testServer.
# ------------------------------------------------------------------------------------------------

#' The browser and notification doubles, scoped to `env`. A notification is kept as
#' "[type duration id] message" (shiny's default duration 5 when the caller gives none), a removal as
#' "remove <id>", a modal as "modal"; a selector update as "<id>: <choices> -> <selected or value>",
#' and an update with a value is queued for the browser double, which sends it back as the input.
omicDaW1InstallDoubles <- function(log, env = parent.frame()) {
    note <- function(text) log$notes <- c(log$notes, text)
    notify <- function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
        type = c("default", "message", "warning", "error"), session = NULL) {
        note(sprintf("[%s %s %s] %s", type[[1L]], if (is.null(duration)) "NULL" else format(duration), id %||% "-",
            paste(as.character(ui), collapse = " ")))
        invisible(id %||% "notification")
    }
    queue <- function(session, input_id, value = NULL, choices = NULL) {
        if (is.null(session)) return(invisible(NULL))
        id <- session$ns(input_id)
        log$updates <- c(log$updates, sprintf("%s: %s -> %s", id,
            if (is.null(choices)) "<same>" else paste(as.character(unlist(choices, use.names = FALSE)), collapse = "|"),
            if (is.null(value)) "<none>" else paste(format(value), collapse = "|")))
        if (!is.null(value)) log$pending[[length(log$pending) + 1L]] <- list(id = id, value = value)
        invisible(NULL)
    }
    domain <- function() shiny::getDefaultReactiveDomain()
    bindings <- list(
        updateSelectInput = function(session = domain(), inputId, label = NULL, choices = NULL, selected = NULL) {
            queue(session, inputId, selected, choices)
        },
        updateSelectizeInput = function(session = domain(), inputId, label = NULL, choices = NULL, selected = NULL,
            options = list(), server = FALSE) queue(session, inputId, selected, choices),
        updateTextAreaInput = function(session = domain(), inputId, label = NULL, value = NULL, placeholder = NULL) {
            queue(session, inputId, value)
        },
        updateTextInput = function(session = domain(), inputId, label = NULL, value = NULL, placeholder = NULL) {
            queue(session, inputId, value)
        },
        updateNumericInput = function(session = domain(), inputId, label = NULL, value = NULL, min = NULL, max = NULL,
            step = NULL) queue(session, inputId, value),
        updateCheckboxInput = function(session = domain(), inputId, label = NULL, value = NULL) queue(session, inputId, value),
        updateTabsetPanel = function(session = domain(), inputId, selected = NULL) queue(session, inputId, selected),
        showNotification = notify,
        removeNotification = function(id, session = domain()) {
            note(paste("remove", id))
            invisible(NULL)
        },
        showModal = function(ui, session = domain()) {
            note("modal")
            invisible(NULL)
        },
        removeModal = function(session = domain()) invisible(NULL))
    do.call(testthat::local_mocked_bindings, c(bindings, list(.package = "shiny", .env = env)))
    imported <- intersect(names(bindings), unlist(getNamespaceImports("MultiScholaR")$shiny, use.names = FALSE))
    if (length(imported)) do.call(testthat::local_mocked_bindings, c(bindings[imported], list(.package = "MultiScholaR", .env = env)))
    invisible(log)
}

#' A digest of what a plot or table kernel returned: a ggplot's data, a heatmap's matrix (and its row
#' clusters), a table's rows.
omicDaW1ValueDigest <- function(value) {
    short <- function(x) substr(guiEntryDigest(x), 1L, 16L)
    if (is.null(value)) return("<NULL>")
    if (inherits(value, "ggplot")) return(paste("ggplot", short(value$data)))
    if (methods::is(value, "Heatmap")) return(paste("Heatmap", short(value@matrix)))
    if (is.list(value) && !is.null(value$plot)) {
        return(sprintf("list(plot = %s, row_clusters = %s)", omicDaW1ValueDigest(value$plot), short(value$row_clusters)))
    }
    if (is.data.frame(value)) return(sprintf("data.frame %dx%d %s", nrow(value), ncol(value), short(value)))
    paste0("<", class(value)[[1L]], ">")
}

#' One kernel call as text: its name, its scalar arguments (and the save's parameters) and a digest of
#' what it returned (of its data, for the table widget).
omicDaW1CallText <- function(name, args, value) {
    keep <- vapply(args, function(arg) is.atomic(arg) && !is.null(arg) && length(arg) <= 3L && is.null(dim(arg)), logical(1))
    named <- names(args) %||% rep("", length(args))
    shown <- vapply(which(keep), function(i) paste0(if (nzchar(named[[i]])) paste0(named[[i]], "=") else "",
        paste(format(args[[i]]), collapse = "|")), "")
    if (is.list(args$params_list)) {
        params <- Filter(function(arg) is.atomic(arg) && length(arg) <= 3L, args$params_list)
        shown <- c(shown, paste0("params_list$", names(params), "=",
            vapply(params, function(arg) paste(format(arg), collapse = "|"), "")))
    }
    data <- if (identical(name, "DT::datatable")) omicDaW1ValueDigest(args[[1L]]) else omicDaW1ValueDigest(value)
    sprintf("%s(%s) -> %s", name, paste(shown, collapse = ", "), data)
}

#' Pass-through recorders on the plot, heatmap, save and table kernels the renders call, scoped to
#' `env`; each call is appended to `acc$calls`. The kernels are the core's (`func_*`, the trx static
#' volcano), so they keep their names through W2 to W5 and are looked up by name.
omicDaW1InstallRecorders <- function(acc, env = parent.frame()) {
    ns <- asNamespace("MultiScholaR")
    kernels <- c("generateLipidDAVolcanoStatic", "generateMetabDAVolcanoStatic", "generateProtDAVolcanoStatic",
        "trxDaStaticVolcano", "generateLipidDAHeatmap", "generateMetabDAHeatmap", "generateProtDAHeatmap",
        "save_heatmap_products")
    recorder <- function(name, original) {
        force(name)
        force(original)
        function(...) {
            value <- original(...)
            acc$calls <- c(acc$calls, omicDaW1CallText(name, list(...), value))
            value
        }
    }
    mocks <- lapply(stats::setNames(kernels, kernels), function(name) recorder(name, get(name, envir = ns)))
    do.call(testthat::local_mocked_bindings, c(mocks, list(.package = "MultiScholaR", .env = env)))
    table <- recorder("DT::datatable", DT::datatable)
    testthat::local_mocked_bindings(datatable = table, .package = "DT", .env = env)
    if ("datatable" %in% unlist(getNamespaceImports("MultiScholaR")$DT, use.names = FALSE)) {
        testthat::local_mocked_bindings(datatable = table, .package = "MultiScholaR", .env = env)
    }
    invisible(acc)
}

#' The tab's reactive values: each field's name and a description of what it references (a short
#' atomic value as itself; a list by its names; a data frame by its shape; any other object by its
#' class), never its content.
omicDaW1TabValues <- function(values) {
    if (is.null(values)) return("<none>")
    fields <- shiny::isolate(shiny::reactiveValuesToList(values))
    fields <- fields[order(names(fields))]
    vapply(fields, function(value) {
        if (is.null(value)) return("<NULL>")
        if (is.data.frame(value)) return(sprintf("<data.frame %dx%d>", nrow(value), ncol(value)))
        if (isS4(value)) return(paste0("<S4 ", class(value)[[1L]], ">"))
        if (is.list(value) && !is.object(value)) return(paste0("<list: ", paste(names(value), collapse = ","), ">"))
        if (is.atomic(value) && is.null(dim(value)) && length(value) <= 10L && !is.object(value)) {
            return(paste(as.character(value), collapse = "|"))
        }
        paste0("<", paste(class(value), collapse = "|"), ">")
    }, "")
}

#' The rows the tab holds: a digest of each long table in its results list (lipid's, metab's and
#' trx's; proteomics' results are a store manifest, digested without its references).
omicDaW1Rows <- function(values) {
    if (is.null(values)) return("<none>")
    results <- shiny::isolate(values$da_results_list)
    if (is.null(results)) return("<NULL>")
    long <- results[grepl("_long$", names(results)) & vapply(results, is.data.frame, logical(1))]
    # A manifest's store references (its `source`, its `results`) carry process-local entity ids: its other fields only.
    if (!length(long)) {
        kept <- intersect(c("schema", "protein_id_column", "sample_id", "contrasts", "parameters", "model"), names(results))
        return(paste("<manifest>", paste(kept, collapse = ","), substr(guiEntryDigest(results[kept]), 1L, 16L)))
    }
    vapply(long, function(table) sprintf("%dx%d %s", nrow(table), ncol(table), substr(guiEntryDigest(table), 1L, 16L)), "")
}

#' A message as captured: the entry suite's masks, then without terminal styling or non-ASCII
#' characters (cli's bullets differ between a UTF-8 console and check's).
omicDaW1Text <- function(x, roots) {
    x <- gsub("\033\\[[0-9;]*m", "", guiEntryMask(x, roots))
    iconv(x, "UTF-8", "ASCII", sub = "")
}

#' What a server returned, by kind (D2 changes lipid's and metab's; (c) records it apart).
omicDaW1Returned <- function(value) {
    if (shiny::is.reactivevalues(value)) return(paste("reactivevalues:", paste(sort(names(value)), collapse = ",")))
    if (inherits(value, "shinyoutput")) return("shinyoutput")
    if (is.list(value)) return(paste("list:", paste(names(value), collapse = ",")))
    paste0("<", class(value)[[1L]], ">")
}

#' Drive one case: mount its server in testServer, set the DA UI's defaults (as the browser sends
#' them), run the steps (named functions of the context) and capture after each step.
#' @param setup The case's fixture: `omic`, `server(acc)` (a server function), `ns` (the DA module
#'   id), `ui` (the DA UI, for its defaults), `bus()` (the workflow bus), `roots` (masked),
#'   `files_root`, and for a managed case `probe`; for proteomics `tab` (the selected tab).
#' @return `captures` (by step) and `returned` (what the DA server returned).
omicDaW1Drive <- function(setup, steps) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    log$updates <- character()
    log$pending <- list()
    omicDaW1InstallDoubles(log)
    acc <- new.env(parent = emptyenv())
    acc$calls <- character()
    acc$captures <- list()
    acc$previous <- list()
    acc$extra <- list()
    acc$operations <- 0L
    acc$errors <- character()
    omicDaW1InstallRecorders(acc)
    # The tab's reactive values where the server does not return them (lipid's and metab's servers at
    # the start commit): their state factories, recorded while they exist.
    for (factory in c("initializeLipidDaServerState", "createMetabDaServerState")) {
        if (exists(factory, envir = asNamespace("MultiScholaR"), inherits = FALSE)) {
            hook <- local({
                make <- get(factory, envir = asNamespace("MultiScholaR"))
                function(...) {
                    values <- make(...)
                    acc$tab <- values
                    values
                }
            })
            do.call(testthat::local_mocked_bindings, c(stats::setNames(list(hook), factory), list(.package = "MultiScholaR")))
        }
    }
    withr::local_seed(20261109L)
    prefix <- paste0(setup$ns, "-")
    # An observer's error reaches no notification; the session's unhandled-error callback records it.
    server <- local({
        mount <- setup$server(acc)
        function(input, output, session) {
            session$onUnhandledError(function(error) acc$errors <- c(acc$errors, paste("<unhandled>", conditionMessage(error))))
            mount(input, output, session)
        }
    })
    text <- function(x) omicDaW1Text(x, setup$roots)
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(server, {
        apply_updates <- function() {
            for (i in seq_len(20L)) {
                if (!length(log$pending)) return(invisible())
                pending <- log$pending
                log$pending <- list()
                values <- stats::setNames(lapply(pending, `[[`, "value"), vapply(pending, `[[`, "", "id"))
                do.call(session$setInputs, values[!duplicated(names(values), fromLast = TRUE)])
            }
        }
        set <- function(...) {
            values <- list(...)
            names(values) <- ifelse(startsWith(names(values), "norm-"), names(values), paste0(prefix, names(values)))
            tryCatch({
                do.call(session$setInputs, values)
                apply_updates()
            }, error = function(e) acc$errors <- c(acc$errors, conditionMessage(e)))
            invisible(NULL)
        }
        read <- function(name) tryCatch(output[[paste0(prefix, name)]], error = function(e) {
            if (inherits(e, c("shiny.silent.error", "shiny.output.cancel"))) "<req>" else paste("<error>", text(conditionMessage(e)))
        })
        defaults <- omicsUiInputDefaults(setup$ui("x"))
        names(defaults) <- sub("^x-", "", names(defaults))
        do.call(set, defaults)
        capture <- function(step) {
            session$flushReact()
            apply_updates()
            bus <- setup$bus()
            manager <- shiny::isolate(bus$state_manager)
            out_names <- sort(names(session$.__enclos_env__$private$outs))
            out_names <- sub(paste0("^", prefix), "", out_names[startsWith(out_names, prefix)])
            # The interactive volcano is D3's: lipid's, metab's and trx's are not read (a managed page would be
            # requested); proteomics' DA-time page is.
            shown <- setdiff(out_names, if (!identical(setup$omic, "prot")) "volcano_glimma")
            # A download output renders its file when read: it is recorded by name (the download step reads it).
            values <- vapply(shown, function(name) {
                if (startsWith(name, "download_") && !endsWith(name, "_why")) return("<download>")
                guiEntryOutputValue(read(name), setup$roots)
            }, "")
            returned <- session$userData$da
            acc$returned <- omicDaW1Returned(returned)
            operations <- NULL
            if (!is.null(setup$probe)) {
                operations <- setup$probe$operations[seq_along(setup$probe$operations) > acc$operations]
                acc$operations <- length(setup$probe$operations)
            }
            files <- unlist(guiEntryArtifacts(setup$files_root, setup$roots))
            record <- c(list(
                outputs = out_names,
                values = values,
                calls = vapply(acc$calls, text, "", USE.NAMES = FALSE),
                notes = vapply(log$notes, text, "", USE.NAMES = FALSE),
                updates = vapply(log$updates, text, "", USE.NAMES = FALSE),
                tab_status = vapply(shiny::isolate(bus$tab_status), as.character, ""),
                history = guiEntryHistory(manager),
                states = tryCatch(omicDaW1Sha(guiEntryStateDigests(manager)), error = function(e) "<none>"),
                tab = omicDaW1TabValues(if (shiny::is.reactivevalues(returned)) returned else acc$tab),
                rows = omicDaW1Rows(if (shiny::is.reactivevalues(returned)) returned else acc$tab),
                files = stats::setNames(as.character(files), names(files)),
                operations = operations,
                errors = vapply(acc$errors, text, "", USE.NAMES = FALSE)), acc$extra)
            # A field the step left as the previous step had it is held as "<unchanged>".
            for (field in c("tab_status", "history", "states", "tab", "rows", "files")) {
                value <- record[[field]]
                if (identical(value, acc$previous[[field]])) record[[field]] <- "<unchanged>"
                acc$previous[[field]] <- value
            }
            log$notes <- character()
            log$updates <- character()
            acc$calls <- character()
            acc$errors <- character()
            acc$extra <- list()
            acc$captures[[step]] <- record
        }
        results <- function() {
            returned <- session$userData$da
            shiny::isolate((if (shiny::is.reactivevalues(returned)) returned else acc$tab)$da_results_list)
        }
        ctx <- list(set = set, read = read, bus = setup$bus, roots = setup$roots, tab = setup$tab, results = results,
            keep = function(name, value) acc$extra[[name]] <- value)
        for (step in names(steps)) {
            steps[[step]](ctx)
            capture(step)
        }
    }))))
    list(captures = acc$captures, returned = acc$returned)
}

#' The download as the browser saves it: the file's name (its date masked) and its bytes' digest.
omicDaW1Download <- function(ctx) {
    path <- ctx$read("download_da_results")
    ctx$keep("download", if (is.character(path) && length(path) == 1L && file.exists(path)) {
        c(file = guiEntryMask(basename(path)), sha256 = digest::digest(file = path, algo = "sha256"))
    } else {
        paste("<no file>", paste(path, collapse = " "))
    })
}

#' Lipid's or metab's fixture: MCI-022's / MCI-016's object (LCMS_Pos and GCMS, groups WT, KO and RES),
#' the case's contrasts and the MCI legacy session file, on an owner of the omic with the project's
#' paths. The bus is the MCI fixtures' (an environment, `module_ci_{lipid,metab}_da_workflow`).
#' @param state Whether the bus has an owner holding the object (its head); FALSE: no owner on the
#'   bus, so nothing is loaded (the omic's "no data" refusal).
#' @param session_assays The session file's `assay_names` (NULL: the object's); `session_file = FALSE`
#'   writes none.
omicDaW1FeatureSetup <- function(omic, contrasts = "multi_group", state = TRUE, session_file = TRUE,
    session_assays = NULL, managed = FALSE, env = parent.frame()) {
    spec <- switch(omic,
        lipid = list(omic_type = "lipidomics", object = module_ci_lipid_da_object, contrasts = module_ci_lipid_da_contrasts,
            session = module_ci_lipid_da_session_data, state_name = "lipid_correlation_filtered",
            file = "lipid_filtered_session_data_latest.rds", server = mod_lipid_da_server, ui = mod_lipid_da_ui),
        metab = list(omic_type = "metabolomics", object = module_ci_metab_da_object, contrasts = module_ci_metab_da_contrasts,
            session = module_ci_metab_da_session_data, state_name = "metab_correlation_filtered",
            file = "metab_filtered_session_data_latest.rds", server = mod_metab_da_server, ui = mod_metab_da_ui))
    root <- normalizePath(withr::local_tempdir(pattern = paste0("kit106-", omic, "-"), .local_envir = env))
    paths <- list(source_dir = file.path(root, "source"), da_output_dir = file.path(root, "da_output"),
        publication_graphs_dir = file.path(root, "publication_graphs"))
    for (path in paths) dir.create(path, recursive = TRUE)
    object <- spec$object()
    bus <- list2env(list(contrasts_tbl = spec$contrasts(contrasts), design_matrix = object@design_matrix,
        config_list = list(da = list(mode = "module-ci")), tab_status = list(setup_import = "complete",
            design_matrix = "complete", quality_control = "complete", normalization = "complete",
            differential_analysis = "pending")), parent = emptyenv())
    if (state) {
        bus <- omicsTestOwner(object, spec$state_name, workflow = bus, omic_type = spec$omic_type, experiment_paths = paths,
            env = env)
    }
    if (session_file) saveRDS(spec$session(assay_names = session_assays), file.path(paths$source_dir, spec$file))
    probe <- NULL
    if (managed) {
        probe <- new.env()
        omicsManagedChainMocks(list(owner = bus$state_manager, workflow = bus, paths = paths, source_dir = paths$source_dir),
            probe, env = env)
    }
    server <- function(acc) {
        function(input, output, session) {
            if (managed) {
                runner <- installWorkflowOmicsActions(session, bus, spec$omic_type, "kit106", paths)
                runner$progress <- module_ci_trx_quiet_progress
            }
            session$userData$da <- spec$server("de", bus, paths, spec$omic_type, "kit106")
        }
    }
    list(omic = omic, server = server, ns = "de", ui = spec$ui, bus = function() bus, roots = root, files_root = root,
        probe = probe)
}

#' Trx's fixture: MCI-030's project (`module_ci_trx_project(module_ci_trx_corpus())`, at
#' `trx_qc_complete`) with the normalisation and DA tabs under the transcriptomics profile, as the
#' shell mounts them (the normalisation first, on the same session, makes the RUVs head the DA runs on).
omicDaW1TrxSetup <- function(managed = FALSE, env = parent.frame()) {
    testthat::skip_if_not_installed("edgeR")
    fixture <- module_ci_trx_project(module_ci_trx_corpus(), env = env)
    paths <- fixture$paths
    project <- dirname(dirname(paths$source_dir))
    probe <- NULL
    if (managed) {
        probe <- new.env()
        omicsManagedChainMocks(fixture, probe, env = env)
    }
    server <- function(acc) {
        function(input, output, session) {
            if (managed) {
                runner <- installWorkflowOmicsActions(session, fixture$workflow, "transcriptomics", "kit106", paths)
                runner$progress <- module_ci_trx_quiet_progress
            }
            config <- omicGuiConfig("transcriptomics")
            mod_omic_norm_server("norm", fixture$workflow, paths, "transcriptomics", "kit106", config = config$norm)
            session$userData$da <- mod_omic_da_server("de", fixture$workflow, paths, "transcriptomics", "kit106",
                config = config$da)
        }
    }
    list(omic = "trx", server = server, ns = "de", ui = function(id) mod_omic_da_ui(id, omicGuiConfig("transcriptomics")$da),
        bus = function() fixture$workflow, roots = unique(c(normalizePath(project, mustWork = FALSE), project)),
        files_root = project, probe = probe)
}

#' Proteomics' fixture: a DIA owner with the project's paths (as test-workflow-saved-da.R makes one),
#' the bus as the proteomics shell keeps it, and the tab selection (`selected_tab`) on `qc`. MCI-009's
#' object has its row names dropped: the DIA reference's tables refuse a data frame with row names,
#' and an application's tables have none.
#' @param state Whether the owner holds the object as `correlation_filtered` (FALSE: an empty owner).
#' @param session_file Whether MCI-009's session payload is written as the legacy export the owner adopts
#'   on the load (its states as records, its workflow type), with MCI-009's annotation file.
omicDaW1ProtSetup <- function(contrasts = "two_group", state = TRUE, session_file = FALSE, env = parent.frame()) {
    root <- normalizePath(withr::local_tempdir(pattern = "kit106-prot-", .local_envir = env))
    paths <- list(source_dir = file.path(root, "source"), da_output_dir = file.path(root, "da_output"),
        publication_graphs_dir = file.path(root, "publication_graphs"))
    for (path in paths) dir.create(path, recursive = TRUE)
    design <- module_ci_prot_da_design()
    rownames(design) <- NULL
    quant <- module_ci_prot_da_table()
    rownames(quant) <- NULL
    object <- module_ci_prot_da_object(design = design, protein_quant_table = quant)
    if (session_file) {
        payload <- module_ci_prot_da_session_payload()
        record <- list(data = object, config = list(), description = "MCI-009 fixture state")
        payload$r6_complete_states <- list(raw_data_s4 = record, correlation_filtered = record)
        payload$current_s4_object <- object
        payload$design_matrix <- design
        payload$workflow_type <- "LFQ"
        module_ci_prot_da_write_session(paths$source_dir, payload)
    }
    tab <- shiny::reactiveVal("qc")
    holder <- new.env(parent = emptyenv())
    server <- function(acc) {
        function(input, output, session) {
            manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit106-prot", "DIA"),
                WorkflowState$new(audit_enabled = FALSE))
            session$onSessionEnded(function() closeDIAStateAdapter(manager))
            manager$.context$reference_states <- TRUE
            manager$.context$experiment_paths <- paths
            session$userData$dia_capacity_manager <- manager
            if (state) manager$saveState("correlation_filtered", object, list(), "MCI-009 fixture state")
            holder$bus <- shiny::reactiveValues(state_manager = manager,
                contrasts_tbl = if (!is.null(contrasts)) module_ci_prot_da_contrasts(contrasts),
                tab_status = list(normalization = "complete", differential_expression = "pending",
                    enrichment_analysis = "disabled"),
                da_analysis_results_list = NULL, da_ui_params = NULL, uniprot_dat_cln = NULL, state_update_trigger = NULL)
            session$userData$da <- mod_prot_da_server("differential_expression", holder$bus, paths, "proteomics", "kit106",
                selected_tab = function() tab())
        }
    }
    list(omic = "prot", server = server, ns = "differential_expression", ui = mod_prot_da_ui,
        bus = function() holder$bus, roots = root, files_root = root, tab = tab)
}

#' The steps of lipid's and metab's cases (both fixtures hold LCMS_Pos and GCMS; contrasts KO_vs_WT and
#' RES_vs_WT).
omicDaW1FeatureSteps <- function(case) {
    run <- function(n) {
        function(ctx) {
            ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
            ctx$set(run_da_analysis = n)
        }
    }
    # The project's work was not exported, so the load asks first (VAL-1254); the answer is yes.
    load <- function(ctx) {
        ctx$set(load_filtered_session = 1L)
        ctx$set(confirm_replace_session = 1L)
    }
    switch(case,
        refusals = list(load_missing = load, run_no_data = run(1L)),
        mismatch = list(load_mismatch = load),
        reordered = list(load_reordered = load),
        no_contrasts = list(run_no_contrasts = run(1L)),
        invalid_preflight = list(run_invalid = run(1L)),
        main = list(
            start = function(ctx) NULL,
            load = load,
            run = run(1L),
            select = function(ctx) ctx$set(volcano_contrast = "RES_vs_WT", volcano_assay = "LCMS_Pos",
                heatmap_contrast = "RES_vs_WT", heatmap_assay = "GCMS", heatmap_top_n = 20, heatmap_clustering = "row",
                heatmap_scaling = "column", heatmap_cluster_method = "average", heatmap_distance_method = "manhattan",
                heatmap_color_scheme = "viridis", heatmap_show_labels = TRUE, table_contrast = "RES_vs_WT",
                table_assay = "LCMS_Pos", table_significance = "up", table_max_rows = 100),
            tree_k = function(ctx) ctx$set(heatmap_clustering = "both", heatmap_tree_cut_method = "k_clusters",
                heatmap_n_clusters = 3),
            tree_height = function(ctx) ctx$set(heatmap_tree_cut_method = "height_cutoff", heatmap_cut_height = 5),
            tree_dynamic = function(ctx) ctx$set(heatmap_tree_cut_method = "dynamic", heatmap_min_cluster_size = 2),
            save_heatmap = function(ctx) ctx$set(save_heatmap = 1L),
            table_down = function(ctx) ctx$set(table_assay = "All", table_significance = "down"),
            table_limit = function(ctx) ctx$set(table_significance = "all", table_max_rows = 5),
            table_combined = function(ctx) ctx$set(table_assay = "Combined"),
            download = omicDaW1Download),
        no_friendly = list(
            run = run(1L),
            table = function(ctx) ctx$set(volcano_contrast = "groupKO-groupWT", volcano_assay = "LCMS_Pos",
                table_contrast = "groupKO-groupWT", table_assay = "All", table_significance = "all")),
        managed = list(
            run = run(1L),
            select = function(ctx) ctx$set(volcano_contrast = "RES_vs_WT", volcano_assay = "GCMS",
                table_contrast = "RES_vs_WT", table_assay = "GCMS", table_significance = "all")))
}

#' The steps of trx's cases (the corpus's one contrast; the assay `counts`).
omicDaW1TrxSteps <- function(case) {
    norm <- function(ctx) {
        ctx$set(`norm-ruv_mode` = "automatic")
        ctx$set(`norm-run_normalization` = 1L)
    }
    run <- function(n) {
        function(ctx) {
            ctx$set(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
            ctx$set(run_da_analysis = n)
        }
    }
    switch(case,
        refusals = list(
            run_no_data = run(1L),
            norm = norm,
            run_no_contrasts = function(ctx) {
                bus <- ctx$bus()
                bus$contrasts_tbl <- bus$contrasts_tbl[0, , drop = FALSE]
                run(2L)(ctx)
            },
            run_invalid = function(ctx) {
                bus <- ctx$bus()
                bus$contrasts_tbl <- module_ci_trx_builder_contrasts("Missing_vs_RPMI=groupMissing-groupRPMI")
                run(3L)(ctx)
            }),
        main = list(
            norm = norm,
            run = run(1L),
            # The table offers "All" only (the long table has no assay column).
            select = function(ctx) ctx$set(volcano_assay = "counts", table_significance = "up", table_max_rows = 100),
            table_down = function(ctx) ctx$set(table_assay = "All", table_significance = "down"),
            table_limit = function(ctx) ctx$set(table_significance = "all", table_max_rows = 5),
            table_combined = function(ctx) ctx$set(table_assay = "Combined"),
            download = omicDaW1Download),
        managed = list(
            norm = norm,
            run = run(1L),
            select = function(ctx) ctx$set(volcano_assay = "counts", table_significance = "all")))
}

#' The steps of proteomics' cases (MCI-009's contrast B_vs_A).
omicDaW1ProtSteps <- function(case) {
    run <- function(n) {
        function(ctx) {
            ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
            ctx$set(run_da_analysis = n)
        }
    }
    open <- function(ctx) ctx$tab("da")
    load <- function(ctx) ctx$set(load_filtered_session = 1L)
    switch(case,
        refusals = list(load_missing = load, run_no_data = run(1L)),
        load = list(load = load, run = run(1L)),
        main = list(
            start = function(ctx) NULL,
            open = open,
            run = run(1L),
            select = function(ctx) ctx$set(volcano_contrast = "B_vs_A", heatmap_contrast = "B_vs_A", heatmap_top_n = 20,
                heatmap_clustering = "row", heatmap_scaling = "column", heatmap_cluster_method = "average",
                heatmap_distance_method = "manhattan", heatmap_color_scheme = "viridis", heatmap_show_labels = TRUE,
                table_contrast = "B_vs_A", table_significance = "up", table_max_rows = 100),
            volcano_unticked = function(ctx) ctx$set(volcano_interactive = FALSE),
            volcano_ticked = function(ctx) ctx$set(volcano_interactive = TRUE),
            volcano_labels = function(ctx) ctx$set(volcano_show_labels = FALSE, volcano_label_top_n = 3),
            tree_k = function(ctx) ctx$set(heatmap_clustering = "both", heatmap_tree_cut_method = "k_clusters",
                heatmap_n_clusters = 3),
            tree_height = function(ctx) ctx$set(heatmap_tree_cut_method = "height_cutoff", heatmap_cut_height = 5),
            tree_dynamic = function(ctx) ctx$set(heatmap_tree_cut_method = "dynamic", heatmap_min_cluster_size = 2),
            tree_none = function(ctx) ctx$set(heatmap_tree_cut_method = "none"),
            dendrogram_off = function(ctx) ctx$set(heatmap_tree_cut_method = "k_clusters", heatmap_show_dendro = FALSE),
            save_heatmap = function(ctx) ctx$set(save_heatmap = 1L),
            table_down = function(ctx) ctx$set(table_significance = "down"),
            table_limit = function(ctx) ctx$set(table_significance = "all", table_max_rows = 5),
            download = omicDaW1Download),
        invalid_preflight = list(open = open, run_invalid = run(1L)),
        no_contrasts = list(open = open, run_no_contrasts = run(1L)))
}

#' Each case: its fixture (made in `env`) and its steps.
omicDaW1CaseSpec <- function(case, env) {
    feature <- function(omic, name, ...) list(setup = omicDaW1FeatureSetup(omic, ..., env = env),
        steps = omicDaW1FeatureSteps(name))
    switch(case,
        lipid_refusals = feature("lipid", "refusals", state = FALSE, session_file = FALSE),
        lipid_mismatch = feature("lipid", "mismatch", session_assays = c("LCMS_Pos", "LCMS_Neg")),
        lipid_reordered = feature("lipid", "reordered", session_assays = c("GCMS", "LCMS_Pos")),
        lipid_no_contrasts = feature("lipid", "no_contrasts", contrasts = "no_contrasts", session_file = FALSE),
        lipid_invalid_preflight = feature("lipid", "invalid_preflight", contrasts = "invalid_term", session_file = FALSE),
        lipid_main = feature("lipid", "main"),
        lipid_no_friendly = feature("lipid", "no_friendly", session_file = FALSE),
        lipid_managed = feature("lipid", "managed", session_file = FALSE, managed = TRUE),
        metab_refusals = feature("metab", "refusals", state = FALSE, session_file = FALSE),
        metab_mismatch = feature("metab", "mismatch", session_assays = c("LCMS_Pos", "LCMS_Neg")),
        metab_reordered = feature("metab", "reordered", session_assays = c("GCMS", "LCMS_Pos")),
        metab_no_contrasts = feature("metab", "no_contrasts", contrasts = "no_contrasts", session_file = FALSE),
        metab_invalid_preflight = feature("metab", "invalid_preflight", contrasts = "invalid_term", session_file = FALSE),
        metab_main = feature("metab", "main"),
        metab_no_friendly = feature("metab", "no_friendly", session_file = FALSE),
        metab_managed = feature("metab", "managed", session_file = FALSE, managed = TRUE),
        trx_refusals = list(setup = omicDaW1TrxSetup(env = env), steps = omicDaW1TrxSteps("refusals")),
        trx_main = list(setup = omicDaW1TrxSetup(env = env), steps = omicDaW1TrxSteps("main")),
        trx_managed = list(setup = omicDaW1TrxSetup(managed = TRUE, env = env), steps = omicDaW1TrxSteps("managed")),
        prot_refusals = list(setup = omicDaW1ProtSetup(state = FALSE, env = env), steps = omicDaW1ProtSteps("refusals")),
        prot_load = list(setup = omicDaW1ProtSetup(state = FALSE, session_file = TRUE, env = env),
            steps = omicDaW1ProtSteps("load")),
        prot_main = list(setup = omicDaW1ProtSetup(env = env), steps = omicDaW1ProtSteps("main")),
        prot_invalid_preflight = list(setup = omicDaW1ProtSetup(contrasts = "invalid_term", env = env),
            steps = omicDaW1ProtSteps("invalid_preflight")),
        prot_no_contrasts = list(setup = omicDaW1ProtSetup(contrasts = NULL, env = env),
            steps = omicDaW1ProtSteps("no_contrasts")))
}

#' The long table of a reference DA's results without its `friendly_name` column (D7: the table
#' filter and selectors on a table that lacks it), scoped to `env`.
omicDaW1DropFriendlyName <- function(omic, env = parent.frame()) {
    name <- if (identical(omic, "lipid")) "runLipidReferenceDaAnalysis" else "runMetabReferenceDaAnalysis"
    long <- if (identical(omic, "lipid")) "da_lipids_long" else "da_metabolites_long"
    original <- get(name, envir = asNamespace("MultiScholaR"))
    mock <- function(...) {
        out <- original(...)
        out$results[[long]]$friendly_name <- NULL
        out
    }
    do.call(testthat::local_mocked_bindings, c(stats::setNames(list(mock), name), list(.package = "MultiScholaR", .env = env)))
}

omicDaW1Runs <- new.env(parent = emptyenv())

#' One case's captures, run once per process (each case has its own fixture and session).
omicDaW1Case <- function(case) {
    if (is.null(omicDaW1Runs[[case]])) {
        env <- environment()
        if (case %in% c("lipid_no_friendly", "metab_no_friendly")) omicDaW1DropFriendlyName(sub("_no_friendly$", "", case))
        spec <- omicDaW1CaseSpec(case, env)
        omicDaW1Runs[[case]] <- omicDaW1Drive(spec$setup, spec$steps)
        if (!is.null(omicDaW1DumpPath())) {
            cat(sprintf("omicDaW1Frozen[[\"%s\"]] <- %s\n\n", case, omicDaW1Code(omicDaW1Runs[[case]]$captures)),
                file = omicDaW1DumpPath(), append = TRUE)
        }
    }
    omicDaW1Runs[[case]]
}

# The frozen captures, per case (the dump's entries, pasted).
# OMIC_DA_FROZEN_START
# KIT-111 W5 (D7), the lead's one attributed re-freeze from two byte-identical dumps: every proteomics DA run's notes
# gain "remove da_working" (F106-02) and every proteomics cluster_summary loses the trailing "NULL" (F106-03).
# Nothing else moved (docs/qa/workflow-execution/kit/kit-111/lane-changes.md).
omicDaW1Frozen <- list()
omicDaW1Frozen[["lipid_refusals"]] <- list(
    load_missing = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready yet: finish the Normalisation tab first (run it, then apply or skip the correlation filter).",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] Session file not found: <ROOT>/source/lipid_filtered_session_data_latest.rds",
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = character(0),
        states = "743a1d2c832c72b269ed1dc4181d24657bf9c7296c6f9b1c4934328d5583605e",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = character(0),
        operations = NULL,
        errors = character(0)),
    run_no_data = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready yet: finish the Normalisation tab first (run it, then apply or skip the correlation filter).",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] No lipidomics data loaded. Import your data first, or load a filtered session saved earlier.",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)))

# Re-recorded for the lipid assay check before the load (UX audit re-audit S3): a refused session changes nothing.
omicDaW1Frozen[["lipid_mismatch"]] <- list(
    load_mismatch = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[error 10 -] The saved session could not be loaded. Your open analysis is unchanged. The saved session's assay names do not match those of its lipid data: session [LCMS_Pos, LCMS_Neg], data [LCMS_Pos, GCMS]"),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>",
            contrasts_available = "<NULL>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>",
            formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["lipid_reordered"]] <- list(
    load_reordered = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session", "modal",
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[message 15 -] Session loaded. Next: press 'Run differential abundance'."),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|GCMS|LCMS_Pos -> <none>",
            "de-heatmap_assay: Combined|GCMS|LCMS_Pos -> <none>",
            "de-table_assay: All|GCMS|LCMS_Pos -> <none>", "de-formula_string: <same> -> ~ 0 + group"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "FALSE", assays_available = "GCMS|LCMS_Pos",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "lipid_correlation_filtered", da_results_list = "<NULL>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["lipid_no_contrasts"]] <- list(
    run_no_contrasts = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>",
            contrasts_display = "No contrasts defined.\nLoad a filtered session or define contrasts in the design tab.",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "No contrasts defined.\nLoad a filtered session or define contrasts in the design tab.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] No contrasts defined. Please define contrasts in the design tab.",
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["lipid_invalid_preflight"]] <- list(
    run_invalid = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "Missing_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<req>",
            da_status = "Not ready: The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...", "remove da_running",
            "[error 5 -] The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps."),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["lipid_main"]] <- list(
    start = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    load = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session", "modal",
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[message 15 -] Session loaded. Next: press 'Run differential abundance'."),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> <none>",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> <none>",
            "de-table_assay: All|LCMS_Pos|GCMS -> <none>", "de-formula_string: <same> -> ~ 0 + group"),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "FALSE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "lipid_correlation_filtered", da_results_list = "<NULL>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 7ea17ea858f9c94dcf637a426e5e108d3f7743c0bd9b905cb166129f25d21558",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 lipids, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, KO_vs_WT: 2 lipids up, 2 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=Combined, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>",
            "generateLipidDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)"),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "lipid_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_lipids_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = c(da_lipids_long = "24x23 276ea5100bd6ff77"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "46",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    select = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9e157007d97d07eef71959e7b4d14333b1bc83b815964b0e8cfee55e1bd8763c",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateLipidDAVolcanoStatic(selected_contrast=RES_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=FALSE, scale_data=column, color_scheme=viridis, show_lipid_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 3x8 <HEX>"),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "lipid_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_lipids_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "47",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    tree_k = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 lipids):\nL_UP, L_TIED\n\nCluster 2 (1 lipids):\nL_DOWN\n\nCluster 3 (1 lipids):\nL_METALESS",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9e157007d97d07eef71959e7b4d14333b1bc83b815964b0e8cfee55e1bd8763c",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateLipidDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_lipid_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=k_clusters, n_clusters=3, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "1|2|1|3",
            current_state_name = "lipid_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_lipids_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    tree_height = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 lipids):\nL_UP, L_TIED\n\nCluster 2 (1 lipids):\nL_DOWN\n\nCluster 3 (1 lipids):\nL_METALESS",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9e157007d97d07eef71959e7b4d14333b1bc83b815964b0e8cfee55e1bd8763c",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateLipidDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_lipid_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=height_cutoff, n_clusters=3, cut_height=5, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    tree_dynamic = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9e157007d97d07eef71959e7b4d14333b1bc83b815964b0e8cfee55e1bd8763c",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateLipidDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_lipid_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=dynamic, n_clusters=3, cut_height=5, min_cluster_size=2) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "lipid_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_lipids_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    save_heatmap = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9e157007d97d07eef71959e7b4d14333b1bc83b815964b0e8cfee55e1bd8763c",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "save_heatmap_products(output_dir=<ROOT>/publication_graphs, file_prefix=lipid_RES_vs_WT, params_list$contrast=RES_vs_WT, params_list$top_n=20, params_list$clustering_method=average, params_list$distance_method=manhattan, params_list$cluster_rows=TRUE, params_list$cluster_cols=TRUE, params_list$scaling=column, params_list$color_scheme=viridis, params_list$tree_cut_method=dynamic, params_list$n_clusters=3, params_list$cut_height=5, params_list$min_cluster_size=2) -> <list>",
        notes = "[message 5 -] Heatmap and cluster info saved to publication_graphs/Heatmap",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "47",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmap/lipid_RES_vs_WT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmap/lipid_RES_vs_WT_heatmap.png` = "<present>",
            `publication_graphs/Heatmap/lipid_RES_vs_WT_heatmap_methods.md` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/lipid_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    table_down = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> ccf3f93e6fe48adf329f7ddb11deee45fd4b5ae2547561785b5b10fe3fb52778",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 2x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_limit = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 598e1e6c00a50de71c21b1f42ab70b68d75f2a50cc823c89541ee4841f069757",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top, caption=Showing the first 5 of 12 rows. Raise Max Rows to see more; Download All Results has every row.) -> data.frame 5x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_combined = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "{\"x\":null,\"evals\":[],\"jsHooks\":[],\"deps\":[{\"name\":\"jquery\",\"version\":\"3.6.0\",\"src\":{\"href\":\"jquery-3.6.0\"},\"meta\":null,\"script\":\"jquery-3.6.0.min.js\",\"stylesheet\":null,\"head\":null,\"attachment\":null,\"all_files\":true},{\"name\":\"dt-core\",\"version\":\"1.13.6\",\"src\":{\"href\":\"dt-core-1.13.6\"},\"meta\":null,\"script\":\"js/jquery.dataTables.min.js\",\"stylesheet\":[\"css/jquery.dataTables.min.css\",\"css/jquery.dataTables.extra.css\"],\"head\":null,\"attachment\":null,\"package\":null,\"all_files\":false},{\"name\":\"crosstalk\",\"version\":\"1.2.2\",\"src\":{\"href\":\"crosstalk-1.2.2\"},\"meta\":null,\"script\":\"js/crosstalk.min.js\",\"stylesheet\":\"css/crosstalk.min.css\",\"head\":null,\"attachment\":null,\"all_files\":true}]}",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 0\nSignificant (adjusted p (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable() -> <NULL>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    download = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "{\"x\":null,\"evals\":[],\"jsHooks\":[],\"deps\":[{\"name\":\"jquery\",\"version\":\"3.6.0\",\"src\":{\"href\":\"jquery-3.6.0\"},\"meta\":null,\"script\":\"jquery-3.6.0.min.js\",\"stylesheet\":null,\"head\":null,\"attachment\":null,\"all_files\":true},{\"name\":\"dt-core\",\"version\":\"1.13.6\",\"src\":{\"href\":\"dt-core-1.13.6\"},\"meta\":null,\"script\":\"js/jquery.dataTables.min.js\",\"stylesheet\":[\"css/jquery.dataTables.min.css\",\"css/jquery.dataTables.extra.css\"],\"head\":null,\"attachment\":null,\"package\":null,\"all_files\":false},{\"name\":\"crosstalk\",\"version\":\"1.2.2\",\"src\":{\"href\":\"crosstalk-1.2.2\"},\"meta\":null,\"script\":\"js/crosstalk.min.js\",\"stylesheet\":\"css/crosstalk.min.css\",\"head\":null,\"attachment\":null,\"all_files\":true}]}",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 0\nSignificant (adjusted p (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 lipids, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0),
        download = c(
            file = "lipidomics_da_results_<DATE>.csv",
            sha256 = "6ba7c37a419bbb27aa98a92bbd18d1d9d5411620cede4c542edff10cf1d6c3d0")))

omicDaW1Frozen[["lipid_no_friendly"]] <- list(
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<error> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "<error> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            ruv_association_warning = "<NULL>",
            volcano_static = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found"),
        calls = c(
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 16x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)"),
        updates = c(
            "de-volcano_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-heatmap_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-table_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>",
            da_results_list = "<list: contrasts_results,da_lipids_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_lipids_long = "24x22 7fddbdb5400fbc8c"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "44",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = NULL,
        errors = c(
            "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            "<unhandled> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            "<unhandled> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.")),
    table = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<error> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "<error> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            ruv_association_warning = "<NULL>",
            volcano_static = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found"),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "45",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = NULL,
        errors = c(
            "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            "<unhandled> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.",
            "<unhandled> Can't subset rows with `results$comparison == selectedContrast | ...`.\nx Logical subscript `results$comparison == selectedContrast | ...` must be size 1 or 24, not 0.")))

omicDaW1Frozen[["metab_refusals"]] <- list(
    load_missing = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready yet: finish the Normalisation tab first (run it, then apply or skip the correlation filter).",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] Session file not found: <ROOT>/source/metab_filtered_session_data_latest.rds",
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = character(0),
        states = "743a1d2c832c72b269ed1dc4181d24657bf9c7296c6f9b1c4934328d5583605e",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = character(0),
        operations = NULL,
        errors = character(0)),
    run_no_data = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready yet: finish the Normalisation tab first (run it, then apply or skip the correlation filter).",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] No metabolomics data loaded. Import your data first, or load a filtered session saved earlier.",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["metab_mismatch"]] <- list(
    load_mismatch = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[error 10 -] The saved session could not be loaded. Your open analysis is unchanged. The saved session's assay names do not match those of its metabolite data: session [LCMS_Pos, LCMS_Neg], data [LCMS_Pos, GCMS]"),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["metab_reordered"]] <- list(
    load_reordered = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[error 10 -] The saved session could not be loaded. Your open analysis is unchanged. The saved session's assay names do not match those of its metabolite data: session [GCMS, LCMS_Pos], data [LCMS_Pos, GCMS]"),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["metab_no_contrasts"]] <- list(
    run_no_contrasts = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>",
            contrasts_display = "No contrasts defined.\nLoad a filtered session or define contrasts in the design tab.",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "No contrasts defined.\nLoad a filtered session or define contrasts in the design tab.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] No contrasts defined. Please define contrasts in the design tab.",
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["metab_invalid_preflight"]] <- list(
    run_invalid = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "Missing_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<req>",
            da_status = "Not ready: The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps.",
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["metab_main"]] <- list(
    start = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    load = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential abundance' to test KO_vs_WT and RES_vs_WT in LCMS_Pos and GCMS.",
            da_summary_stats = "<req>", download_da_results = "<download>",
            heatmap_manual_save_warning = "<NULL>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL loading_session] Loading filtered session...", "remove loading_session", "modal",
            "[default NULL loading_session] Loading filtered session...", "remove loading_session",
            "[message 15 -] Session loaded. Next: press 'Run differential abundance'."),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> <none>",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> <none>",
            "de-table_assay: All|LCMS_Pos|GCMS -> <none>", "de-formula_string: <same> -> ~ 0 + group"),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "FALSE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "metab_correlation_filtered", da_results_list = "<NULL>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6f00963dafc5c403b37f5cd0242adf4d47fa30b05fbc677ef33065bc934ff69a",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 metabolites, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, KO_vs_WT: 2 metabolites up, 2 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=Combined, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>",
            "generateMetabDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)"),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "metab_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_metabolites_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = c(da_metabolites_long = "24x24 56abbd25334e3edb"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "46",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    select = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6086b49a5ab6c2b49cce08a16470e42c3cbcf47b4b17937a5cb8b9eb59a726f0",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateMetabDAVolcanoStatic(selected_contrast=RES_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=FALSE, scale_data=column, color_scheme=viridis, show_metabolite_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 3x8 <HEX>"),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<NULL>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "metab_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_metabolites_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "47",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    tree_k = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 metabolites):\nM_UP, M_TIED\n\nCluster 2 (1 metabolites):\nM_DOWN\n\nCluster 3 (1 metabolites):\nM_METALESS",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6086b49a5ab6c2b49cce08a16470e42c3cbcf47b4b17937a5cb8b9eb59a726f0",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateMetabDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_metabolite_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=k_clusters, n_clusters=3, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "1|2|1|3",
            current_state_name = "metab_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_metabolites_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    tree_height = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 metabolites):\nM_UP, M_TIED\n\nCluster 2 (1 metabolites):\nM_DOWN\n\nCluster 3 (1 metabolites):\nM_METALESS",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6086b49a5ab6c2b49cce08a16470e42c3cbcf47b4b17937a5cb8b9eb59a726f0",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateMetabDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_metabolite_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=height_cutoff, n_clusters=3, cut_height=5, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    tree_dynamic = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6086b49a5ab6c2b49cce08a16470e42c3cbcf47b4b17937a5cb8b9eb59a726f0",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "generateMetabDAHeatmap(selected_contrast=RES_vs_WT, selected_assay=GCMS, top_n=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_metabolite_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=dynamic, n_clusters=3, cut_height=5, min_cluster_size=2) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "LCMS_Pos|GCMS",
            contrasts_available = "<data.frame 2x3>", current_col_clusters = "<hclust>",
            current_heatmap_plot = "<S4 Heatmap>", current_row_clusters = "<NULL>",
            current_state_name = "metab_correlation_filtered",
            da_results_list = "<list: contrasts_results,da_metabolites_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "~ 0 + group"),
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    save_heatmap = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6086b49a5ab6c2b49cce08a16470e42c3cbcf47b4b17937a5cb8b9eb59a726f0",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "save_heatmap_products(output_dir=<ROOT>/publication_graphs, file_prefix=metab_RES_vs_WT, params_list$contrast=RES_vs_WT, params_list$top_n=20, params_list$clustering_method=average, params_list$distance_method=manhattan, params_list$cluster_rows=TRUE, params_list$cluster_cols=TRUE, params_list$scaling=column, params_list$color_scheme=viridis, params_list$tree_cut_method=dynamic, params_list$n_clusters=3, params_list$cut_height=5, params_list$min_cluster_size=2) -> <list>",
        notes = "[message 5 -] Heatmap and cluster info saved to publication_graphs/Heatmap",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "5",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "47",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmap/metab_RES_vs_WT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmap/metab_RES_vs_WT_heatmap.png` = "<present>",
            `publication_graphs/Heatmap/metab_RES_vs_WT_heatmap_methods.md` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>",
            `source/contrast_strings.tab` = "59203a60981346e442e3fefca096f1f7a288d18abaaafa9ab80a21bbdb01724e",
            `source/design_matrix.tab` = "c3435c79da809286aebfaa17f024efdea7282282a0904b2f5f1477f4790b6983",
            `source/metab_filtered_session_data_latest.rds` = "<present>"),
        operations = NULL,
        errors = character(0)),
    table_down = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 9d0bdc311f894762144225e9e0c25619ef7223cffe5291575426cdbbf08eb0bb",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 2x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_limit = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 8c65a6ee370e49ab07f8cbf5f7e84bceb3219e0531ba2eafbe5ff18d67a222f5",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top, caption=Showing the first 5 of 12 rows. Raise Max Rows to see more; Download All Results has every row.) -> data.frame 5x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_combined = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 8c65a6ee370e49ab07f8cbf5f7e84bceb3219e0531ba2eafbe5ff18d67a222f5",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top, caption=Showing the first 5 of 12 rows. Raise Max Rows to see more; Download All Results has every row.) -> data.frame 5x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    download = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "KO_vs_WT\nRES_vs_WT", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 8c65a6ee370e49ab07f8cbf5f7e84bceb3219e0531ba2eafbe5ff18d67a222f5",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 metabolites, RES_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0),
        download = c(
            file = "metabolomics_da_results_<DATE>.csv",
            sha256 = "8eeca4be30862f06b1e53cbcffb9ff6efdf327272eeccc6d4798864cecc0633c")))

omicDaW1Frozen[["metab_no_friendly"]] <- list(
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6f00963dafc5c403b37f5cd0242adf4d47fa30b05fbc677ef33065bc934ff69a",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            ruv_association_warning = "<NULL>",
            volcano_static = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found"),
        calls = c(
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 16x8 <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)"),
        updates = c(
            "de-volcano_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-heatmap_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-table_contrast: groupKO-groupWT|groupRES-groupWT -> groupKO-groupWT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>",
            da_results_list = "<list: contrasts_results,da_metabolites_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_metabolites_long = "24x23 d883b407c56c6eb4"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "44",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = NULL,
        errors = c(
            "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found")),
    table = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6f00963dafc5c403b37f5cd0242adf4d47fa30b05fbc677ef33065bc934ff69a",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found",
            ruv_association_warning = "<NULL>",
            volcano_static = "<error> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found"),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 12x8 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "45",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = NULL,
        errors = "<unhandled> i In argument: `comparison == comparison_to_search | friendly_name == comparison_to_search`.\nCaused by error:\n! object 'friendly_name' not found"))

omicDaW1Frozen[["trx_refusals"]] <- list(
    run_no_data = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready: run the normalisation first.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] Run the normalisation first: the differential analysis runs on the normalised data.",
        updates = character(0),
        tab_status = c(
            quality_control = "complete", normalization = "pending", differential_analysis = "disabled",
            session_summary = "disabled"),
        history = c("initial", "trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete"),
        states = "d6b0c4f539ac28e638197e985adea5895477821122c9dee997f57ebc72f6859c",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "13",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)),
    norm = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready: run the normalisation first.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = "DT::datatable(rownames=FALSE) -> data.frame 6x6 <HEX>",
        notes = "[message 5 -] Normalisation complete. Next: check the PCA and RLE plots, then open the Differential expression tab.",
        updates = character(0),
        tab_status = c(
            quality_control = "complete", normalization = "complete", differential_analysis = "disabled",
            session_summary = "disabled"),
        history = c(
            "initial", "trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete", "trx_ruvs"),
        states = "df988f28050cb4208913df3b7437864986f9138aeb3e9857a6f8000acb87b368",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "25",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "5",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)),
    run_no_contrasts = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready: run the normalisation first.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = "[error 5 -] No contrasts defined. Please define contrasts in the design tab.",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    run_invalid = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready: run the normalisation first.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_running] Running differential expression analysis...", "remove da_running",
            paste("[error 10 -] Analysis error: the comparison Missing_vs_RPMI needs 'groupMissing', and the model has no term of",
                "that name. It is missing when no sample is in that group, or when the formula has an intercept ('~ 0 + group' has none)")),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "27",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "5",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["trx_main"]] <- list(
    norm = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Not ready: run the normalisation first.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = "DT::datatable(rownames=FALSE) -> data.frame 6x6 <HEX>",
        notes = "[message 5 -] Normalisation complete. Next: check the PCA and RLE plots, then open the Differential expression tab.",
        updates = character(0),
        tab_status = c(
            quality_control = "complete", normalization = "complete", differential_analysis = "disabled",
            session_summary = "disabled"),
        history = c(
            "initial", "trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete", "trx_ruvs"),
        states = "df988f28050cb4208913df3b7437864986f9138aeb3e9857a6f8000acb87b368",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "25",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "5",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)),
    run = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 46d417ba80aab4f1d3ac1214c2d97ae6158c84449936654eea20ce484b47d958",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 36x6 <HEX>",
            "trxDaStaticVolcano(selected_contrast=Sera_vs_RPMI, selected_assay=counts, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 36x6 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential expression analysis...", "remove da_running",
            "[message 5 -] Differential expression analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables and volcano plots)"),
        updates = c(
            "de-volcano_contrast: Sera_vs_RPMI -> Sera_vs_RPMI",
            "de-heatmap_contrast: Sera_vs_RPMI -> Sera_vs_RPMI",
            "de-table_contrast: Sera_vs_RPMI -> Sera_vs_RPMI", "de-volcano_assay: Combined|counts -> counts",
            "de-heatmap_assay: Combined|counts -> Combined", "de-table_assay: All -> All"),
        tab_status = c(
            quality_control = "complete", normalization = "complete", differential_analysis = "complete",
            session_summary = "disabled"),
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>",
            da_results_list = "<list: contrasts_results,da_genes_long,per_assay_results,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,annotation_column>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_genes_long = "187x11 c20b4c4ec4d91de2"),
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "31",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "6",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx-da-fit-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/da_genes/de_results_Sera_vs_RPMI.csv` = "edc16f07c51d1ec8859409b41c2365b38867aab523209532c671eb516d9b1c75",
            `results/transcriptomics/da_genes/ruv_optimization_summary.txt` = "<present>",
            `results/transcriptomics/da_genes/top_de_genes.tsv` = "be28531b2bcad7bcb6a4900a932a53285d49e48d74ed721b6a0c5ed2045e3a45",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)),
    select = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 41fa0aba713084e6996aebea1910db207027c1c8246692bf385c64ec40b71494",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "trxDaStaticVolcano(selected_contrast=Sera_vs_RPMI, selected_assay=counts, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 13x6 <HEX>"),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "32",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "6",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx-da-fit-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/da_genes/de_results_Sera_vs_RPMI.csv` = "edc16f07c51d1ec8859409b41c2365b38867aab523209532c671eb516d9b1c75",
            `results/transcriptomics/da_genes/ruv_optimization_summary.txt` = "<present>",
            `results/transcriptomics/da_genes/top_de_genes.tsv` = "be28531b2bcad7bcb6a4900a932a53285d49e48d74ed721b6a0c5ed2045e3a45",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = NULL,
        errors = character(0)),
    table_down = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> d6d85a859dfcfee3fb3a9bbff0fc1d3403d4181f7899383a98afb83261b27912",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 23x6 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_limit = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 8cc3f1d23fa9d1b60040d69655793ad66bdb4f1e6c79a189cc26c3803f092767",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top, caption=Showing the first 5 of 187 rows. Raise Max Rows to see more; Download All Results has every row.) -> data.frame 5x6 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_combined = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "{\"x\":null,\"evals\":[],\"jsHooks\":[],\"deps\":[{\"name\":\"jquery\",\"version\":\"3.6.0\",\"src\":{\"href\":\"jquery-3.6.0\"},\"meta\":null,\"script\":\"jquery-3.6.0.min.js\",\"stylesheet\":null,\"head\":null,\"attachment\":null,\"all_files\":true},{\"name\":\"dt-core\",\"version\":\"1.13.6\",\"src\":{\"href\":\"dt-core-1.13.6\"},\"meta\":null,\"script\":\"js/jquery.dataTables.min.js\",\"stylesheet\":[\"css/jquery.dataTables.min.css\",\"css/jquery.dataTables.extra.css\"],\"head\":null,\"attachment\":null,\"package\":null,\"all_files\":false},{\"name\":\"crosstalk\",\"version\":\"1.2.2\",\"src\":{\"href\":\"crosstalk-1.2.2\"},\"meta\":null,\"script\":\"js/crosstalk.min.js\",\"stylesheet\":\"css/crosstalk.min.css\",\"head\":null,\"attachment\":null,\"all_files\":true}]}",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 0\nSignificant (FDR (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = "DT::datatable() -> <NULL>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    download = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "{\"x\":null,\"evals\":[],\"jsHooks\":[],\"deps\":[{\"name\":\"jquery\",\"version\":\"3.6.0\",\"src\":{\"href\":\"jquery-3.6.0\"},\"meta\":null,\"script\":\"jquery-3.6.0.min.js\",\"stylesheet\":null,\"head\":null,\"attachment\":null,\"all_files\":true},{\"name\":\"dt-core\",\"version\":\"1.13.6\",\"src\":{\"href\":\"dt-core-1.13.6\"},\"meta\":null,\"script\":\"js/jquery.dataTables.min.js\",\"stylesheet\":[\"css/jquery.dataTables.min.css\",\"css/jquery.dataTables.extra.css\"],\"head\":null,\"attachment\":null,\"package\":null,\"all_files\":false},{\"name\":\"crosstalk\",\"version\":\"1.2.2\",\"src\":{\"href\":\"crosstalk-1.2.2\"},\"meta\":null,\"script\":\"js/crosstalk.min.js\",\"stylesheet\":\"css/crosstalk.min.css\",\"head\":null,\"attachment\":null,\"all_files\":true}]}",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 0\nSignificant (FDR (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0),
        download = c(
            file = "transcriptomics_da_results_<DATE>.csv",
            sha256 = "64e4be031b74a95e099186b1f61ba02de17a1213dfc7dc2ed11138d11cd9f365")))

omicDaW1Frozen[["prot_refusals"]] <- list(
    load_missing = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning", "volcano_glimma",
            "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "No contrasts available.\nComplete normalisation and\ncorrelation filtering first.",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[NOT READY] No data is loaded yet.\nFinish the Normalisation tab, then come back here.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = "[error 10 -] The saved session could not be loaded. No exported session data found. Please export session data from the Normalisation tab first.",
        updates = character(0),
        tab_status = c(
            normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled"),
        history = "initial",
        states = "6fd42083fde9c0d24d05ab41df9d5bc4835696e0abd42b463a04efc255c3d1c0",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "<NULL>", current_col_clusters = "<NULL>",
            current_row_clusters = "<NULL>", current_s4_object = "<NULL>", da_results_list = "<NULL>",
            formula_from_s4 = "<NULL>", volcano_plot_identity = "<NULL>"),
        rows = "<NULL>",
        files = c(`<store entries>..workflow-entities/entities/dia-state-<ID>` = "2"),
        operations = NULL,
        errors = character(0)),
    run_no_data = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning", "volcano_glimma",
            "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "No contrasts available.\nComplete normalisation and\ncorrelation filtering first.",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[NOT READY] No data is loaded yet.\nFinish the Normalisation tab, then come back here.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = "[error 10 -] Error in differential abundance analysis: no filtered protein data is loaded.",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["prot_load"]] <- list(
    load = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[READY] 1 comparison will be tested.\nPress 'Run differential abundance' to start.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = c(
            "[message 5 -] Protein annotations loaded for 6 proteins (UniProt).",
            "[message 10 -] Session of <TIME> loaded.\n\nData Summary:\n- Proteins: 6\n- Samples: 4\n- Contrasts: 1\n- State: correlation_filtered\n- Export time: <TIME>\n\nNext: press 'Run differential abundance'."),
        updates = c(
            "differential_expression-formula_string: <same> -> ~ 0 + group",
            "differential_expression-volcano_contrast: groupB-groupA -> <none>",
            "differential_expression-heatmap_contrast: groupB-groupA -> <none>",
            "differential_expression-table_contrast: groupB-groupA -> <none>",
            "differential_expression-formula_string: <same> -> ~ 0 + group"),
        tab_status = c(
            normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled",
            quality_control = "complete", design_matrix = "complete", setup_import = "complete"),
        history = c("raw_data_s4", "correlation_filtered"),
        states = "482262ee3c967fcc3cb47199cafeab8db582af062118fd3327c6a4156d7f0900",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<NULL>", formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "10",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "3",
            `source/.dia-native-legacy-<HEX>/legacy-protein-qc/ruv_normalised_results_cln_with_replicates.tsv` = "00600417dee1d305e8e7ab21e4fc6a3d52b6ae698d3b63e18a6ea21c00e4cb10",
            `source/.dia-native-legacy-<HEX>/legacy-source/accession_cleanup_results.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/contrast_strings.tab` = "b716382161ee90e4d400ea4d077b4d9f824820070c6a03a9a1124ecabb757816",
            `source/.dia-native-legacy-<HEX>/legacy-source/design_matrix.tab` = "8812863972c9c16304791cc9cf303a962eaef1b1cb0a8fd193b98acfd414303d",
            `source/.dia-native-legacy-<HEX>/legacy-source/fasta_metadata.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/mixed_species_analysis.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/qc_params.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/ruv_optimization_results.RDS` = "<present>",
            `source/accession_cleanup_results.RDS` = "<present>",
            `source/contrast_strings.tab` = "b716382161ee90e4d400ea4d077b4d9f824820070c6a03a9a1124ecabb757816",
            `source/design_matrix.tab` = "8812863972c9c16304791cc9cf303a962eaef1b1cb0a8fd193b98acfd414303d",
            `source/fasta_metadata.RDS` = "<present>",
            `source/filtered_session_data_latest.rds` = "<present>",
            `source/mixed_species_analysis.RDS` = "<present>", `source/qc_params.RDS` = "<present>",
            `source/ruv_optimization_results.RDS` = "<present>", `source/uniprot_dat_cln.RDS` = "<present>"),
        operations = NULL,
        errors = character(0)),
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupB-groupA",
            da_residual_df_lines = "<ui> 5846db2573eaff941cc41d57f48c71cfc21ad83fd5ed7424e4d6ed6ba745448d",
            da_results_table = "<req>",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_working] Running differential abundance analysis...",
            "[warning NULL da_before_reason] The results files have no 'log2_before_normalisation' columns: the values before normalisation are not available for these results. To include them, run the analysis again from the imported data.",
            "[message 5 -] Differential abundance analysis completed successfully!", "remove da_working"),
        updates = c(
            "differential_expression-volcano_contrast: B_vs_A -> <none>",
            "differential_expression-heatmap_contrast: B_vs_A -> <none>",
            "differential_expression-table_contrast: B_vs_A -> <none>",
            "differential_expression-formula_string: <same> -> ~ 0 + group"),
        tab_status = c(
            normalization = "complete", differential_expression = "complete", enrichment_analysis = "pending",
            quality_control = "complete", design_matrix = "complete", setup_import = "complete",
            differential_abundance = "complete"),
        history = "<unchanged>",
        states = "7e1a8182730004cc025d6add91d479791499372f67fa94cb5c0d4401f5ac4fe3",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<manifest> schema,protein_id_column,sample_id,contrasts,parameters,model 6d717a5f431db257",
        files = c(
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "2",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-state-<ID>` = "21",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>.source/.dia-native-legacy-<ID>/.workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-protein-qc/ruv_normalised_results_cln_with_replicates.tsv` = "00600417dee1d305e8e7ab21e4fc6a3d52b6ae698d3b63e18a6ea21c00e4cb10",
            `source/.dia-native-legacy-<HEX>/legacy-source/accession_cleanup_results.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/contrast_strings.tab` = "b716382161ee90e4d400ea4d077b4d9f824820070c6a03a9a1124ecabb757816",
            `source/.dia-native-legacy-<HEX>/legacy-source/design_matrix.tab` = "8812863972c9c16304791cc9cf303a962eaef1b1cb0a8fd193b98acfd414303d",
            `source/.dia-native-legacy-<HEX>/legacy-source/fasta_metadata.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/mixed_species_analysis.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/qc_params.RDS` = "<present>",
            `source/.dia-native-legacy-<HEX>/legacy-source/ruv_optimization_results.RDS` = "<present>",
            `source/accession_cleanup_results.RDS` = "<present>",
            `source/contrast_strings.tab` = "b716382161ee90e4d400ea4d077b4d9f824820070c6a03a9a1124ecabb757816",
            `source/design_matrix.tab` = "8812863972c9c16304791cc9cf303a962eaef1b1cb0a8fd193b98acfd414303d",
            `source/fasta_metadata.RDS` = "<present>",
            `source/filtered_session_data_latest.rds` = "<present>",
            `source/mixed_species_analysis.RDS` = "<present>", `source/qc_params.RDS` = "<present>",
            `source/ruv_optimization_results.RDS` = "<present>", `source/uniprot_dat_cln.RDS` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["prot_main"]] <- list(
    start = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "No contrasts available.\nComplete normalisation and\ncorrelation filtering first.",
            da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[NOT READY] No data is loaded yet.\nFinish the Normalisation tab, then come back here.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = c(
            normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled"),
        history = c("initial", "correlation_filtered"),
        states = "3a69181ec204208698f47019efc2cf574bfec461bf61ff3effd0820746d01416",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "<NULL>", current_col_clusters = "<NULL>",
            current_row_clusters = "<NULL>", current_s4_object = "<NULL>", da_results_list = "<NULL>",
            formula_from_s4 = "<NULL>", volcano_plot_identity = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "4",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)),
    open = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[READY] 1 comparison will be tested.\nPress 'Run differential abundance' to start.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = character(0),
        updates = c(
            "differential_expression-formula_string: <same> -> ~ 0 + group",
            "differential_expression-volcano_contrast: groupB-groupA -> <none>",
            "differential_expression-heatmap_contrast: groupB-groupA -> <none>",
            "differential_expression-table_contrast: groupB-groupA -> <none>"),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<NULL>", formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_working] Running differential abundance analysis...",
            "[warning NULL da_before_reason] The results files have no 'log2_before_normalisation' columns: the values before normalisation are not available for these results. To include them, run the analysis again from the imported data.",
            "[message 5 -] Differential abundance analysis completed successfully!", "remove da_working"),
        updates = c(
            "differential_expression-volcano_contrast: B_vs_A -> <none>",
            "differential_expression-heatmap_contrast: B_vs_A -> <none>",
            "differential_expression-table_contrast: B_vs_A -> <none>"),
        tab_status = c(
            normalization = "complete", differential_expression = "complete", enrichment_analysis = "pending",
            differential_abundance = "complete"),
        history = "<unchanged>",
        states = "99c689e16d8b1d149293c11278cf9d9fbf0f3ab3701d12f06ea6c014b24e280f",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<manifest> schema,protein_id_column,sample_id,contrasts,parameters,model 6d717a5f431db257",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "15",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    select = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 4\n----------------------------------\n\nCluster 1 (1 proteins):\nP1\n\nCluster 2 (1 proteins):\nP2\n\nCluster 3 (1 proteins):\nP3\n\nCluster 4 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = c(
            "generateProtDAVolcanoStatic(selected_contrast=B_vs_A, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=10) -> ggplot <HEX>",
            "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=FALSE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=k_clusters, n_clusters=4, cut_height=0.5, min_cluster_size=3, show_dendrogram=TRUE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE) -> data.frame 3x5 <HEX>"),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "1|2|3|4",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "18",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    volcano_unticked = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 4\n----------------------------------\n\nCluster 1 (1 proteins):\nP1\n\nCluster 2 (1 proteins):\nP2\n\nCluster 3 (1 proteins):\nP3\n\nCluster 4 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    volcano_ticked = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 4\n----------------------------------\n\nCluster 1 (1 proteins):\nP1\n\nCluster 2 (1 proteins):\nP2\n\nCluster 3 (1 proteins):\nP3\n\nCluster 4 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = character(0),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    volcano_labels = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 4\n----------------------------------\n\nCluster 1 (1 proteins):\nP1\n\nCluster 2 (1 proteins):\nP2\n\nCluster 3 (1 proteins):\nP3\n\nCluster 4 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAVolcanoStatic(selected_contrast=B_vs_A, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=FALSE, n_labels=3) -> ggplot <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    tree_k = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=k_clusters, n_clusters=3, cut_height=0.5, min_cluster_size=3, show_dendrogram=TRUE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "1|1|2|3",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "2",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "19",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    tree_height = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 2\n----------------------------------\n\nCluster 1 (3 proteins):\nP1, P2, P3\n\nCluster 2 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=height_cutoff, n_clusters=3, cut_height=5, min_cluster_size=3, show_dendrogram=TRUE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "1|1|1|2",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "3",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "20",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    tree_dynamic = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 4\n----------------------------------\n\nCluster 1 (1 proteins):\nP1\n\nCluster 2 (1 proteins):\nP2\n\nCluster 3 (1 proteins):\nP3\n\nCluster 4 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=dynamic, n_clusters=3, cut_height=5, min_cluster_size=2, show_dendrogram=TRUE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "1|2|3|4",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "4",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "21",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    tree_none = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=3, cut_height=5, min_cluster_size=2, show_dendrogram=TRUE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "5",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "22",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    dendrogram_off = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "generateProtDAHeatmap(selected_contrast=B_vs_A, top_n_genes=20, clustering_method=average, distance_method=manhattan, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=column, color_scheme=viridis, show_gene_names=TRUE, da_q_val_thresh=0.05, tree_cut_method=k_clusters, n_clusters=3, cut_height=5, min_cluster_size=2, show_dendrogram=FALSE) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "groupB-groupA",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "1|1|2|3",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "6",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "23",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    save_heatmap = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "save_heatmap_products(output_dir=<ROOT>/publication_graphs, file_prefix=prot_B_vs_A, params_list$contrast=B_vs_A, params_list$top_n=20, params_list$clustering_method=average, params_list$distance_method=manhattan, params_list$cluster_rows=TRUE, params_list$cluster_cols=TRUE, params_list$scaling=column, params_list$color_scheme=viridis, params_list$tree_cut_method=k_clusters, params_list$n_clusters=3, params_list$cut_height=5, params_list$min_cluster_size=2) -> <list>",
        notes = "[message 5 -] Heatmap and cluster info saved to publication_graphs/Heatmap",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-<ID>` = "1",
            `<store entries>..workflow-entities/entities/da-selection-product-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-heatmap-<ID>` = "6",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "23",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupB-groupA_long_annot.tsv` = "ec3fc50d19727fc84a926257ec7c5c38dd3f52f9727960049bc393aa7109acdc",
            `da_output/da_proteins_groupB-groupA_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmap/prot_B_vs_A_clusters.csv` = "297557cb0dfdc9797f9f058e6828e3abaa3bf575fe716b3801f7fd727a4d6c81",
            `publication_graphs/Heatmap/prot_B_vs_A_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmap/prot_B_vs_A_heatmap.png` = "<present>",
            `publication_graphs/Heatmap/prot_B_vs_A_heatmap_methods.md` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/B_vs_A.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "37ad8ee32da381db8b51e5b8e4c52d94e24e26fe9df022f1d199d73bdecb7453",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupB-groupA.png` = "<present>"),
        operations = NULL,
        errors = character(0)),
    table_down = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 58f224d8a866a5fde18e8b7458bca0a54b811a703c1ac85540106398261d2cb1",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE) -> data.frame 1x5 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    table_limit = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 28d96c7f374d675909ec2329d0752055a00140eb99ffb58df1fe13f98509a13a",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = "DT::datatable(extensions=Buttons, rownames=FALSE) -> data.frame 5x5 <HEX>",
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)),
    download = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "Total Clusters: 3\n----------------------------------\n\nCluster 1 (2 proteins):\nP1, P2\n\nCluster 2 (1 proteins):\nP3\n\nCluster 3 (1 proteins):\nP6",
            contrasts_display = "groupB-groupA", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 28d96c7f374d675909ec2329d0752055a00140eb99ffb58df1fe13f98509a13a",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "Total proteins: 6\nSignificant (adjusted p-value (BH) < 0.050): 4\nUp-regulated: 3\nDown-regulated: 1\nNot tested (no value in a compared group): 0\nFold-change cutoff: 0.00",
            download_da_results = "<download>",
            heatmap_plot = "<plot> alt=Heatmap of up to 20 proteins, B_vs_A. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_glimma = "<ui> 73c44ae1693604c10844cc5c9de34fb80b1564aa1020ce713c66b11c9420153e",
            volcano_plot_static = "<plot> alt=Volcano plot, B_vs_A: 3 proteins up, 1 down and 2 not significant at adjusted p-value (BH) < 0.05 and log2 fold change of at least 0."),
        calls = character(0),
        notes = "[warning NULL da_before_reason] The results files have no 'log2_before_normalisation' columns: the values before normalisation are not available for these results. To include them, run the analysis again from the imported data.",
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0),
        download = c(
            file = "proteomics_da_results_<DATE>.csv",
            sha256 = "b1b90ee67bd92e9a362d5d72e3fb404a586a46088174cbcdb41b231e119dc201")))

omicDaW1Frozen[["prot_invalid_preflight"]] <- list(
    open = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning", "volcano_glimma",
            "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupZ-groupA", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[READY] 1 comparison will be tested.\nPress 'Run differential abundance' to start.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = character(0),
        updates = c(
            "differential_expression-formula_string: <same> -> ~ 0 + group",
            "differential_expression-volcano_contrast: groupZ-groupA -> <none>",
            "differential_expression-heatmap_contrast: groupZ-groupA -> <none>",
            "differential_expression-table_contrast: groupZ-groupA -> <none>"),
        tab_status = c(
            normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled"),
        history = c("initial", "correlation_filtered"),
        states = "3a69181ec204208698f47019efc2cf574bfec461bf61ff3effd0820746d01416",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "groupZ-groupA",
            current_col_clusters = "<NULL>", current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<NULL>", formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "4",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)),
    run_invalid = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning", "volcano_glimma",
            "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupZ-groupA", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[READY] 1 comparison will be tested.\nPress 'Run differential abundance' to start.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_working] Running differential abundance analysis...",
            "[error 10 -] Error in differential abundance analysis: The comparison 'groupZ-groupA' needs group 'Z', which has no sample. Groups with samples: 'A' and 'B'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps.",
            "remove da_working"),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["prot_no_contrasts"]] <- list(
    open = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupA-groupB", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[READY] 1 comparison will be tested.\nPress 'Run differential abundance' to start.",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = "[warning 5 -] No user-specified contrasts found. Auto-generating all possible contrasts.",
        updates = c(
            "differential_expression-formula_string: <same> -> ~ 0 + group",
            "differential_expression-volcano_contrast: groupA-groupB -> <none>",
            "differential_expression-heatmap_contrast: groupA-groupB -> <none>",
            "differential_expression-table_contrast: groupA-groupB -> <none>"),
        tab_status = c(
            normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled"),
        history = c("initial", "correlation_filtered"),
        states = "3a69181ec204208698f47019efc2cf574bfec461bf61ff3effd0820746d01416",
        tab = c(
            analysis_complete = "FALSE", contrasts_available = "<array>", current_col_clusters = "<NULL>",
            current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<NULL>", formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "4",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "3"),
        operations = NULL,
        errors = character(0)),
    run_no_contrasts = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_plot", "ruv_association_warning",
            "volcano_glimma", "volcano_plot_static"),
        values = c(
            cluster_summary = "No clusters defined. Enable clustering and tree cutting on the heatmap.",
            contrasts_display = "groupA-groupB", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs",
            da_summary_stats = "<req>", download_da_results = "<download>", heatmap_plot = "<req>",
            ruv_association_warning = "<NULL>", volcano_glimma = "<req>", volcano_plot_static = "<req>"),
        calls = character(0),
        notes = c(
            "[default NULL da_working] Running differential abundance analysis...",
            "[warning NULL da_before_reason] The results files have no 'log2_before_normalisation' columns: the values before normalisation are not available for these results. To include them, run the analysis again from the imported data.",
            "[message 5 -] Differential abundance analysis completed successfully!", "remove da_working"),
        updates = c(
            "differential_expression-volcano_contrast: A_vs_B -> <none>",
            "differential_expression-heatmap_contrast: A_vs_B -> <none>",
            "differential_expression-table_contrast: A_vs_B -> <none>"),
        tab_status = c(
            normalization = "complete", differential_expression = "complete", enrichment_analysis = "pending",
            differential_abundance = "complete"),
        history = "<unchanged>",
        states = "96ea5f3f44745bbabaffc3efe2043f8042a9ee8b075e2b48f3d74c35e656a7d8",
        tab = c(
            analysis_complete = "TRUE", contrasts_available = "<array>", current_col_clusters = "<NULL>",
            current_row_clusters = "<NULL>",
            current_s4_object = "<list: schema,owner,kind,identity,payload,metadata,parent_id,revision,entity_id>",
            da_results_list = "<list: schema,source,protein_id_column,sample_id,contrasts,results,parameters,model>",
            formula_from_s4 = "~ 0 + group", volcano_plot_identity = "<NULL>"),
        rows = "<manifest> schema,protein_id_column,sample_id,contrasts,parameters,model 30c3bb52ef90322e",
        files = c(
            `<store entries>..workflow-entities/entities/DA-contrast-output-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules-<ID>` = "1",
            `<store entries>..workflow-entities/entities/DA-contrast-output-num_sig_da_molecules_first_go-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-base-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-contrasted-fit-<ID>` = "1",
            `<store entries>..workflow-entities/entities/dia-state-<ID>` = "15",
            `<store entries>..workflow-entities/entities/dia-table-<ID>` = "8",
            `<store entries>..workflow-entities/entities/dia-volcano-html-<ID>` = "1",
            `da_output/da_proteins_groupA-groupB_long_annot.tsv` = "55dd3735057513cd7caeb5f3644f87b5899d04fac1bb1d2b8bc15a2e1e26dca1",
            `da_output/da_proteins_groupA-groupB_long_annot.xlsx` = "<present>",
            `publication_graphs/Interactive_Volcano_Plots/A_vs_B.html` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.pdf` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.png` = "<present>",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.tab` = "b2b7e05735711ddf6960cf0f9128da58de884bca12a0ab8e9ff216212de4474d",
            `publication_graphs/NumSigDaMolecules/da_proteins_num_sig_da_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupA-groupB.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/groupA-groupB.png` = "<present>"),
        operations = NULL,
        errors = character(0)))

omicDaW1Frozen[["lipid_managed"]] <- list(
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 7ea17ea858f9c94dcf637a426e5e108d3f7743c0bd9b905cb166129f25d21558",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 lipids, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, KO_vs_WT: 2 lipids up, 2 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateLipidDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 16x8 <HEX>",
            "generateLipidDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateLipidDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_lipid_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...",
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working",
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working",
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working",
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)",
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working"),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = c("initial", "lipid_correlation_filtered"),
        states = "9e234f5c19e68c52cd7e23174fd5610877747d4c7139c973cdfd63148df840f4",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<hclust>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "<NULL>", current_state_name = "<NULL>",
            da_results_list = "<list: da_lipids_long,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column,download_columns,write_download>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_lipids_long = "24x17 731129c5141db751"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "15",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = c(
            "lipid_da_contrast", "lipid_da_contrast", "lipid_da_tab_results", "lipid_da_publication",
            "lipid_volcano_page"),
        errors = character(0)),
    select = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 071c8eea35768ff97b5bd7d2125278c0a19bdb05be690c4fd00da8a883d785fa",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total lipids: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 lipids, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 lipids up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateLipidDAVolcanoStatic(selected_contrast=RES_vs_WT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 6x8 <HEX>"),
        notes = c(
            "[default NULL lipidomics_action_working] Applying lipidomics step ...",
            "remove lipidomics_action_working"),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "16",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/lipid_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.tsv` = "7c5d4512ed93e003a23a40f57eaeeed5ef2fa6d0d543878f367205ef95a86450",
            `da_output/de_gcms_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.tsv` = "e466d918f4639d78b1bc2c92a5c5bff839fcb0405f9398d982853e60cbe07d2b",
            `da_output/de_gcms_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.tsv` = "54f7af3c363c994b020e2388c8125a414b7dc524e018a3ade24118bcc9334ed2",
            `da_output/de_posmode_lipids_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.tsv` = "2471fe40a150922d6dc9a11592dd91147c8ca6c2b0c59f2f13b7fd143d78af73",
            `da_output/de_posmode_lipids_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/lipids_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = "lipid_volcano_page",
        errors = character(0)))

omicDaW1Frozen[["metab_managed"]] <- list(
    run = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 6f00963dafc5c403b37f5cd0242adf4d47fa30b05fbc677ef33065bc934ff69a",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 metabolites, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, KO_vs_WT: 2 metabolites up, 2 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=LCMS_Pos, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupKO-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupKO-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "generateMetabDAVolcanoStatic(selected_contrast=groupRES-groupWT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=groupRES-groupWT, selected_assay=GCMS, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 16x8 <HEX>",
            "generateMetabDAVolcanoStatic(selected_contrast=KO_vs_WT, selected_assay=LCMS_Pos, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "generateMetabDAHeatmap(selected_contrast=KO_vs_WT, selected_assay=Combined, top_n=50, clustering_method=ward.D2, distance_method=euclidean, cluster_rows=TRUE, cluster_cols=TRUE, scale_data=row, color_scheme=RdBu, show_metabolite_names=FALSE, da_q_val_thresh=0.05, tree_cut_method=none, n_clusters=4, cut_height=10, min_cluster_size=5) -> list(plot = Heatmap <HEX>, row_clusters = <HEX>)",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 8x8 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential abundance analysis...",
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working",
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working",
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working",
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working", "remove da_running",
            "[message 5 -] Differential abundance analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables, volcano plots, heatmaps)",
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working"),
        updates = c(
            "de-volcano_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-heatmap_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-table_contrast: KO_vs_WT|RES_vs_WT -> KO_vs_WT",
            "de-volcano_assay: Combined|LCMS_Pos|GCMS -> LCMS_Pos",
            "de-heatmap_assay: Combined|LCMS_Pos|GCMS -> Combined",
            "de-table_assay: All|LCMS_Pos|GCMS -> All"),
        tab_status = c(
            setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "complete"),
        history = c("initial", "metab_correlation_filtered"),
        states = "2bcb7d92fea939441acc2e9388bc9c62d550d8e6ff27f1559c6dce0688fae017",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<hclust>", current_heatmap_plot = "<S4 Heatmap>",
            current_row_clusters = "<NULL>", current_state_name = "<NULL>",
            da_results_list = "<list: da_metabolites_long,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,da_significance_method,annotation_column,download_columns,write_download>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_metabolites_long = "24x18 c768886fb8c68c99"),
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "15",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = c(
            "metab_da_contrast", "metab_da_contrast", "metab_da_tab_results", "metab_da_publication",
            "metab_volcano_page"),
        errors = character(0)),
    select = list(
        outputs = c(
            "cluster_summary", "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status",
            "da_summary_stats", "download_da_results", "heatmap_manual_save_warning", "heatmap_plot",
            "ruv_association_warning", "volcano_glimma", "volcano_static"),
        values = c(
            cluster_summary = "<req>", contrasts_display = "KO_vs_WT\nRES_vs_WT",
            da_residual_df_lines = "<NULL>",
            da_results_table = "<text> b39eb8e319f971d9736e60993780aabe18edecffa419bdcbd950ed369fdc23e7",
            da_status = "Analysis Complete\n\nLCMS_Pos:\n  Up: 5 | Down: 3 | NS: 4\nGCMS:\n  Up: 5 | Down: 3 | NS: 4",
            da_summary_stats = "Total metabolites: 6\nSignificant (adjusted p (BH) < 0.050): 4 (66.7%)\n  Up-regulated: 3\n  Down-regulated: 1\nNot tested (no value in a compared group): 0",
            download_da_results = "<download>",
            heatmap_manual_save_warning = "<ui> d8f274824ed4309fb02d78cc2743a801e20311d9178a5fe7ce5ed9a2a1b7473e",
            heatmap_plot = "<plot> alt=Heatmap of up to 50 metabolites, KO_vs_WT. The values are in the Results Table tab.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, RES_vs_WT: 3 metabolites up, 1 down and 2 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "generateMetabDAVolcanoStatic(selected_contrast=RES_vs_WT, selected_assay=GCMS, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 6x8 <HEX>"),
        notes = c(
            "[default NULL metabolomics_action_working] Applying metabolomics step ...",
            "remove metabolomics_action_working"),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = c(
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "16",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "7",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab-da-fit-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/metab_da_contrast-da_contrast-<ID>` = "2",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-<ID>` = "11",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-figure-asset-<ID>` = "19",
            `<store entries>.source/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "2",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.tsv` = "e0cf0e391382b0735f583b77ddcdab4a3197cc3fc3b9e705edb064b090aa23b9",
            `da_output/de_gcms_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.tsv` = "db9cf3d47e2444075addf031e530a37b2ecb23445f2912c9fa879d2e5e4da410",
            `da_output/de_gcms_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.tsv` = "22f90293efc486675564c95d75ef7057603f6dda1667a8ab41cc213c4adc27ec",
            `da_output/de_posmode_metabolites_groupKO-groupWT_long_annot.xlsx` = "<present>",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.tsv` = "d156e90bc4aec74fc5223fba0cd5b9b7ed7825b78de4337fd01c0419d5aa9622",
            `da_output/de_posmode_metabolites_groupRES-groupWT_long_annot.xlsx` = "<present>",
            `publication_graphs/Heatmaps/all_heatmaps_combined.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/gcms_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupKO-groupWT_heatmap.png` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.pdf` = "<present>",
            `publication_graphs/Heatmaps/posmode_groupRES-groupWT_heatmap.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_barplot.png` = "<present>",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.tab` = "2a211249359a5c2ddab4229bf55df4a978c9aa567c350df4d91d097d2e47f34b",
            `publication_graphs/NumSigDeMolecules/metabolites_num_sig_de_molecules.xlsx` = "<present>",
            `publication_graphs/Volcano_Plots/all_volcano_plots_combined.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/gcms_groupRES-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupKO-groupWT.png` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.pdf` = "<present>",
            `publication_graphs/Volcano_Plots/posmode_groupRES-groupWT.png` = "<present>"),
        operations = "metab_volcano_page",
        errors = character(0)))

omicDaW1Frozen[["trx_managed"]] <- list(
    norm = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>", da_results_table = "<req>",
            da_status = "Ready. Press 'Run differential expression' to test Sera_vs_RPMI. The test uses your filtered read counts and allows for sequencing depth (TMM factors). It also adjusts for 2 unwanted factors from the normalisation.", da_summary_stats = "<req>",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>", volcano_static = "<req>"),
        calls = "DT::datatable(rownames=FALSE) -> data.frame 6x6 <HEX>",
        notes = c(
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[message 5 -] Normalisation complete. Next: check the PCA and RLE plots, then open the Differential expression tab.",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working"),
        updates = character(0),
        tab_status = c(
            quality_control = "complete", normalization = "complete", differential_analysis = "disabled",
            session_summary = "disabled"),
        history = c(
            "initial", "trx_raw_data_s4", "trx_expression_filtered", "trx_qc_complete", "trx_ruvs"),
        states = "df988f28050cb4208913df3b7437864986f9138aeb3e9857a6f8000acb87b368",
        tab = c(
            analysis_complete = "FALSE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>", da_results_list = "<NULL>", formula_from_s4 = "<NULL>"),
        rows = "<NULL>",
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "42",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "5",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = c(
            "trx_qc_figures", "trx_tmm_logcpm", "trx_ruv_grid", "trx_ruvs", "trx_qc_figures",
            "trx_qc_figures", "trx_ruv_publication", "trx_composite_figure", "trx_ruv_diagnostics",
            "trx_ruv_diagnostics"),
        errors = character(0)),
    run = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 46d417ba80aab4f1d3ac1214c2d97ae6158c84449936654eea20ce484b47d958",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 36x6 <HEX>",
            "trxDaStaticVolcano(selected_contrast=Sera_vs_RPMI, selected_assay=counts, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 36x6 <HEX>"),
        notes = c(
            "[default NULL da_running] Running differential expression analysis...",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working", "remove da_running",
            "[message 5 -] Differential expression analysis complete!",
            "[message 5 -] Differential abundance results saved to disk (tables and volcano plots)",
            "[default NULL transcriptomics_action_working] Applying transcriptomics step ...",
            "remove transcriptomics_action_working"),
        updates = c(
            "de-volcano_contrast: Sera_vs_RPMI -> Sera_vs_RPMI",
            "de-heatmap_contrast: Sera_vs_RPMI -> Sera_vs_RPMI",
            "de-table_contrast: Sera_vs_RPMI -> Sera_vs_RPMI", "de-volcano_assay: Combined|counts -> counts",
            "de-heatmap_assay: Combined|counts -> Combined", "de-table_assay: All -> All"),
        tab_status = c(
            quality_control = "complete", normalization = "complete", differential_analysis = "complete",
            session_summary = "disabled"),
        history = "<unchanged>",
        states = "<unchanged>",
        tab = c(
            analysis_complete = "TRUE", assays_available = "<NULL>", contrasts_available = "<NULL>",
            current_col_clusters = "<NULL>", current_heatmap_plot = "<NULL>", current_row_clusters = "<NULL>",
            current_state_name = "<NULL>",
            da_results_list = "<list: da_genes_long,significant_counts,qvalue_warnings,da_q_val_thresh,treat_lfc_cutoff,failed_contrasts,annotation_column,download_columns,write_download>",
            formula_from_s4 = "<NULL>"),
        rows = c(da_genes_long = "187x11 c20b4c4ec4d91de2"),
        files = c(
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-state-<ID>` = "51",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/dia-table-<ID>` = "6",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/omics-volcano-html-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/partitioned-table-<ID>` = "2",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx-da-fit-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_da_contrast-da_contrast-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_expression_filter-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruv_grid-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_ruvs-<ID>` = "1",
            `<store entries>.scripts/transcriptomics/.dia-native-<ID>/.workflow-entities/entities/trx_tmm_logcpm-<ID>` = "1",
            `results/transcriptomics/da_genes/de_results_Sera_vs_RPMI.csv` = "edc16f07c51d1ec8859409b41c2365b38867aab523209532c671eb516d9b1c75",
            `results/transcriptomics/da_genes/ruv_optimization_summary.txt` = "<present>",
            `results/transcriptomics/da_genes/top_de_genes.tsv` = "be28531b2bcad7bcb6a4900a932a53285d49e48d74ed721b6a0c5ed2045e3a45",
            `results/transcriptomics/gene_qc/ruv_normalised_log_values.tsv` = "6c48d848c75b74e4423eddf93337837c895043dc8ce88010f0968a610708687a",
            `results/transcriptomics/gene_qc/trx_raw_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_raw_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_ruvs_rle.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_pca.png` = "<present>",
            `results/transcriptomics/gene_qc/trx_tmm_rle.png` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/NumSigDeMolecules/summary_barplot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/Volcano_Plots/volcano_plot_Sera_vs_RPMI.png` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_optimization_summary.xlsx` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/canonical_correlation_panels.png` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.pdf` = "<present>",
            `results/transcriptomics/publication_graphs/normalization_comparison_grid.png` = "<present>",
            `results/transcriptomics/publication_graphs/ruv_factors_design.png` = "<present>",
            `scripts/transcriptomics/design_matrix.tab` = "e3b6f40550967e975506c582126b035f5fcc887aae4ffe97e3200f3999a3584e",
            `scripts/transcriptomics/import_sources/counts.tsv` = "2c9e3b6290daf902297e7dab06425b831bfeb6261bd5b5d1819e6fd3e21dde49"),
        operations = c(
            "trx_da_contrast", "trx_da_tab_results", "trx_da_publication", "trx_volcano_page"),
        errors = character(0)),
    select = list(
        outputs = c(
            "contrasts_display", "da_residual_df_lines", "da_results_table", "da_status", "da_summary_stats",
            "da_test_notice", "download_da_results", "formula_display", "ruv_association_warning",
            "volcano_glimma", "volcano_static"),
        values = c(
            contrasts_display = "Sera_vs_RPMI", da_residual_df_lines = "<NULL>",
            da_results_table = "<text> 46d417ba80aab4f1d3ac1214c2d97ae6158c84449936654eea20ce484b47d958",
            da_status = "Analysis Complete\n\ncounts:\n  Up: 13 | Down: 23 | NS: 151",
            da_summary_stats = "Total genes: 187\nSignificant (FDR (BH) < 0.050): 36 (19.3%)\n  Up-regulated: 13\n  Down-regulated: 23",
            da_test_notice = "<NULL>", download_da_results = "<download>",
            formula_display = "Run the normalisation first; the model is built from its design.",
            ruv_association_warning = "<NULL>",
            volcano_static = "<plot> alt=Volcano plot, Sera_vs_RPMI: 13 genes up, 23 down and 151 not significant at the analysis's threshold (0.05)."),
        calls = c(
            "trxDaStaticVolcano(selected_contrast=Sera_vs_RPMI, selected_assay=counts, da_q_val_thresh=0.05, lfc_threshold=0, show_labels=TRUE, n_labels=15) -> ggplot <HEX>",
            "DT::datatable(extensions=Buttons, rownames=FALSE, filter=top) -> data.frame 187x6 <HEX>"),
        notes = character(0),
        updates = character(0),
        tab_status = "<unchanged>",
        history = "<unchanged>",
        states = "<unchanged>",
        tab = "<unchanged>",
        rows = "<unchanged>",
        files = "<unchanged>",
        operations = character(0),
        errors = character(0)))
# OMIC_DA_FROZEN_END

# A refused run leaves its line under the status; these are the frozen captures' steps after one.
omicDaRefusedLines <- list(
    lipid_refusals = list(run_no_data = "No lipidomics data loaded. Please load a filtered session first"),
    metab_refusals = list(run_no_data = "No metabolomics data loaded. Please load a filtered session first"),
    trx_refusals = list(run_no_data = "Run the normalisation first: the differential analysis runs on the normalised data",
        run_no_contrasts = "No contrasts defined. Please define contrasts in the design tab",
        run_invalid = paste("the comparison Missing_vs_RPMI needs 'groupMissing', and the model has no term of that name. It is",
            "missing when no sample is in that group, or when the formula has an intercept ('~ 0 + group' has none)")),
    lipid_no_contrasts = list(run_no_contrasts = "No contrasts defined. Please define contrasts in the design tab"),
    metab_no_contrasts = list(run_no_contrasts = "No contrasts defined. Please define contrasts in the design tab"),
    lipid_invalid_preflight = list(run_invalid = paste("The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample.",
        "Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps")),
    metab_invalid_preflight = list(run_invalid = paste("The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample.",
        "Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps")),
    prot_invalid_preflight = list(run_invalid = paste("The comparison 'groupZ-groupA' needs group 'Z', which has no sample.",
        "Groups with samples: 'A' and 'B'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps")),
    prot_refusals = list(run_no_data = "Error in differential abundance analysis: no filtered protein data is loaded"))
for (case in names(omicDaRefusedLines)) {
    for (step in names(omicDaRefusedLines[[case]])) {
        omicDaW1Frozen[[case]][[step]]$values[["da_status"]] <- paste0(omicDaW1Frozen[[case]][[step]]$values[["da_status"]],
            "\n\nThe last run was refused: ", omicDaRefusedLines[[case]][[step]], ".")
    }
}

# A refusal line makes the status render again, so these two steps say the present state, not the one last rendered
# before the normalisation; the line of the refusal before the normalisation stays until a run succeeds.
omicDaW1Frozen$trx_refusals$run_no_contrasts$values[["da_status"]] <- sub("Not ready: run the normalisation first.",
    "No contrasts defined.\nDefine contrasts in the design tab.",
    omicDaW1Frozen$trx_refusals$run_no_contrasts$values[["da_status"]], fixed = TRUE)
omicDaW1Frozen$trx_refusals$run_invalid$values[["da_status"]] <- sub("Not ready: run the normalisation first.",
    paste("Ready. Press 'Run differential expression' to test Missing_vs_RPMI. The test uses your filtered read counts and",
        "allows for sequencing depth (TMM factors). It also adjusts for 2 unwanted factors from the normalisation."),
    omicDaW1Frozen$trx_refusals$run_invalid$values[["da_status"]], fixed = TRUE)
omicDaW1Frozen$trx_refusals$norm$values[["da_status"]] <- paste0(omicDaW1Frozen$trx_refusals$norm$values[["da_status"]],
    "\n\nThe last run was refused: ", omicDaRefusedLines$trx_refusals$run_no_data, ".")

# A proteomics design saved without comparisons: the page says that every pair of groups is compared.
for (step in names(omicDaW1Frozen$prot_no_contrasts)) {
    omicDaW1Frozen$prot_no_contrasts[[step]]$values[["contrasts_display"]] <- sub("^groupA-groupB$", paste0(
        "The design was saved without comparisons, so every pair of groups is compared (1 comparison).\ngroupA-groupB"),
        omicDaW1Frozen$prot_no_contrasts[[step]]$values[["contrasts_display"]])
}
# Its results record that the run generated the pairs.
for (step in names(omicDaW1Frozen$prot_no_contrasts)) if (length(omicDaW1Frozen$prot_no_contrasts[[step]]$tab)) {
    omicDaW1Frozen$prot_no_contrasts[[step]]$tab[["da_results_list"]] <- sub(",parameters,model>", ",parameters,comparisons_generated,model>",
        omicDaW1Frozen$prot_no_contrasts[[step]]$tab[["da_results_list"]], fixed = TRUE)
}

expectOmicDaW1Case <- function(case) {
    seen <- omicDaW1Case(case)$captures
    frozen <- omicDaW1Frozen[[case]]
    testthat::expect_false(is.null(frozen), info = case)
    testthat::expect_identical(names(seen), names(frozen), info = case)
    for (step in names(frozen)) {
        for (field in union(names(frozen[[step]]), names(seen[[step]]))) {
            if (identical(field, "values")) {
                for (name in union(names(frozen[[step]]$values), names(seen[[step]]$values))) {
                    testthat::expect_identical(unname(seen[[step]]$values[name]), unname(frozen[[step]]$values[name]),
                        info = paste(case, step, name))
                }
            } else if (identical(field, "outputs")) {
                testthat::expect_setequal(seen[[step]]$outputs, frozen[[step]]$outputs)
            } else {
                testthat::expect_identical(seen[[step]][[field]], frozen[[step]][[field]], info = paste(case, step, field))
            }
        }
    }
}

for (case in c("lipid_refusals", "lipid_mismatch", "lipid_reordered", "lipid_no_contrasts", "lipid_invalid_preflight",
    "lipid_main", "lipid_no_friendly", "metab_refusals", "metab_mismatch", "metab_reordered", "metab_no_contrasts",
    "metab_invalid_preflight", "metab_main", "metab_no_friendly", "trx_refusals", "trx_main", "prot_refusals",
    "prot_load", "prot_main", "prot_invalid_preflight", "prot_no_contrasts")) {
    local({
        name <- case
        test_that(sprintf("(b) in process: %s", name), expectOmicDaW1Case(name))
    })
}

for (case in c("lipid_managed", "metab_managed", "trx_managed")) {
    local({
        name <- case
        test_that(sprintf("(b-managed) %s: the worker's operations in order, the notifications, tab_status and the rows", name),
            expectOmicDaW1Case(name))
    })
}

# ------------------------------------------------------------------------------------------------
# (c) The per-omic differences (design D7), as today's behaviour, from the (b) captures.
# ------------------------------------------------------------------------------------------------

omicDaW1Notes <- function(case, step) omicDaW1Case(case)$captures[[step]]$notes

test_that("(c) the refusal order: metab refuses an invalid preflight before the running notice, lipid after it; no data and no contrasts come first for lipid, metab and trx", {
    running <- "[default NULL da_running] Running differential expression analysis..."
    running_abundance <- "[default NULL da_running] Running differential abundance analysis..."
    lipid <- omicDaW1Notes("lipid_invalid_preflight", "run_invalid")
    expect_identical(lipid, c(running_abundance, "remove da_running",
        "[error 5 -] The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps."))
    expect_identical(omicDaW1Notes("metab_invalid_preflight", "run_invalid"),
        "[error 5 -] The comparison 'groupMISSING-groupWT' needs group 'MISSING', which has no sample. Groups with samples: 'KO', 'RES' and 'WT'. Change the comparison on the Design tab, or keep samples of that group in the earlier steps.")
    # Trx has no app-side preflight: the declaration refuses the contrast after the running notice.
    trx <- omicDaW1Notes("trx_refusals", "run_invalid")
    expect_identical(trx[1:2], c(running, "remove da_running"))
    expect_match(trx[[3]], "^\\[error 10 -\\] Analysis error: the comparison Missing_vs_RPMI needs 'groupMissing'")
    expect_identical(omicDaW1Notes("lipid_refusals", "run_no_data"),
        "[error 5 -] No lipidomics data loaded. Import your data first, or load a filtered session saved earlier.")
    expect_identical(omicDaW1Notes("metab_refusals", "run_no_data"),
        "[error 5 -] No metabolomics data loaded. Import your data first, or load a filtered session saved earlier.")
    expect_identical(omicDaW1Notes("trx_refusals", "run_no_data"),
        "[error 5 -] Run the normalisation first: the differential analysis runs on the normalised data.")
    no_contrasts <- "[error 5 -] No contrasts defined. Please define contrasts in the design tab."
    for (case in c("lipid_no_contrasts", "metab_no_contrasts")) expect_identical(omicDaW1Notes(case, "run_no_contrasts"), no_contrasts)
    expect_identical(omicDaW1Notes("trx_refusals", "run_no_contrasts"), no_contrasts)
    # Proteomics' run plugin: its own notice id and texts; an empty contrast table is auto-generated on the tab's opening.
    expect_identical(omicDaW1Notes("prot_refusals", "run_no_data"), "[error 10 -] Error in differential abundance analysis: no filtered protein data is loaded.")
    expect_identical(omicDaW1Notes("prot_invalid_preflight", "run_invalid")[[1L]],
        "[default NULL da_working] Running differential abundance analysis...")
    expect_identical(omicDaW1Notes("prot_no_contrasts", "open"),
        "[warning 5 -] No user-specified contrasts found. Auto-generating all possible contrasts.")
})

test_that("(c) the assay check: lipid compares the session's assay names as a set, metab in order; each with its own text", {
    # Each of these loads is over unexported work, so it asks first and loads on the answer.
    loaded <- c("[default NULL loading_session] Loading filtered session...", "remove loading_session", "modal",
        "[default NULL loading_session] Loading filtered session...", "remove loading_session",
        "[message 15 -] Session loaded. Next: press 'Run differential abundance'.")
    expect_identical(omicDaW1Notes("lipid_reordered", "load_reordered"), loaded)
    expect_identical(omicDaW1Notes("lipid_main", "load"), loaded)
    expect_identical(omicDaW1Notes("metab_main", "load"), loaded)
    expect_identical(omicDaW1Notes("lipid_mismatch", "load_mismatch")[[3L]], paste("[error 10 -] The saved session could not be loaded. Your open analysis is unchanged. The saved",
        "session's assay names do not match those of its lipid data: session [LCMS_Pos, LCMS_Neg], data [LCMS_Pos, GCMS]"))
    expect_identical(omicDaW1Notes("metab_mismatch", "load_mismatch")[[3L]], paste("[error 10 -] The saved session could not be loaded. Your open analysis is unchanged. Session",
        "The saved session's assay names do not match those of its metabolite data: session [LCMS_Pos, LCMS_Neg], data [LCMS_Pos, GCMS]"))
    expect_identical(omicDaW1Notes("metab_reordered", "load_reordered")[[3L]], paste("[error 10 -] The saved session could not be loaded. Your open analysis is unchanged.",
        "The saved session's assay names do not match those of its metabolite data: session [GCMS, LCMS_Pos], data [LCMS_Pos, GCMS]"))
})

test_that("(c) the table filter: \"Combined\" selects every assay for metab and none for lipid and trx; a long table without friendly_name", {
    value <- function(case, step, output) omicDaW1Case(case)$captures[[step]]$values[[output]]
    expect_identical(value("lipid_main", "table_combined", "da_summary_stats"),
        "Total lipids: 0\nSignificant (adjusted p (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0\nNot tested (no value in a compared group): 0")
    expect_identical(value("metab_main", "table_combined", "da_summary_stats"),
        "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 6\n  Down-regulated: 2\nNot tested (no value in a compared group): 0")
    expect_identical(value("trx_main", "table_combined", "da_summary_stats"),
        "Total genes: 0\nSignificant (FDR (BH) < 0.050): 0 (0.0%)\n  Up-regulated: 0\n  Down-regulated: 0")
    # Without friendly_name, lipid's filter fails (its `|` with an absent column) and metab's matches on comparison.
    expect_match(value("lipid_no_friendly", "table", "da_summary_stats"), "^<error> Can't subset rows")
    expect_identical(value("metab_no_friendly", "table", "da_summary_stats"),
        "Total metabolites: 12\nSignificant (adjusted p (BH) < 0.050): 8 (66.7%)\n  Up-regulated: 4\n  Down-regulated: 4\nNot tested (no value in a compared group): 0")
})

test_that("(c, D2) the value each DA server returns today: lipid its outputs, metab its registrations, trx and proteomics their reactive values", {
    # D2: the frame returns its reactive values for every omic. W3 and W4 change lipid's and metab's (a recorded divergence;
    # no caller reads the value) and retarget these two lines. W3: lipid's are the frame's reactive values (trx's fields).
    expect_identical(omicDaW1Case("lipid_refusals")$returned, paste0("reactivevalues: analysis_complete,assays_available,",
        "contrasts_available,current_col_clusters,current_heatmap_plot,current_row_clusters,current_state_name,da_results_list,",
        "formula_from_s4"))
    # W4: metab's are the frame's reactive values (lipid's and trx's fields).
    expect_identical(omicDaW1Case("metab_refusals")$returned, paste0("reactivevalues: analysis_complete,assays_available,",
        "contrasts_available,current_col_clusters,current_heatmap_plot,current_row_clusters,current_state_name,da_results_list,",
        "formula_from_s4"))
    expect_identical(omicDaW1Case("trx_refusals")$returned, paste0("reactivevalues: analysis_complete,assays_available,",
        "contrasts_available,current_col_clusters,current_heatmap_plot,current_row_clusters,current_state_name,da_results_list,",
        "formula_from_s4"))
    expect_identical(omicDaW1Case("prot_refusals")$returned, paste0("reactivevalues: analysis_complete,contrasts_available,",
        "current_col_clusters,current_row_clusters,current_s4_object,da_results_list,formula_from_s4,volcano_plot_identity"))
})

# ------------------------------------------------------------------------------------------------
# W3 (D3, F106-05): the shared frame (R/mod_omic_da.R, R/mod_omic_da_panels.R) for lipid and trx, written before
# it (kit-106/w3/test-first.txt). The interactive volcano is unticked in the UI, `<req>` until ticked, then the
# binding's `<prefix>_volcano_page` (in process and managed); the tab's reactive values hold no state, widget or
# page bytes. F106-05: an owner whose head is its initial state is refused as no data.
# ------------------------------------------------------------------------------------------------

#' The paths in a tab's reactive values to a state (an omic's assay data object, or a state owner), a widget, a tag or
#' raw bytes. The heatmap's last drawing (`current_heatmap_plot`, the plot Save Heatmap writes; W1 (b) pins it) is left
#' out; so are the model fits the in-process kernel's list carries (trx's edgeR `qlf`), which are not states.
omicDaW3Heavy <- function(values) {
    found <- character()
    states <- c(lipidomicsDeclarationBinding$class, metabolomicsDeclarationBinding$class, transcriptomicsDeclarationBinding$class)
    walk <- function(x, path) {
        state <- isS4(x) && any(vapply(states, function(class) methods::is(x, class), logical(1)))
        if (state || inherits(x, c("DIAStateAdapter", "htmlwidget", "shiny.tag", "shiny.tag.list")) || is.raw(x)) {
            found <<- c(found, path)
        } else if (is.list(x) && !is.data.frame(x)) {
            for (i in seq_along(x)) walk(x[[i]], paste0(path, "$", if (is.null(names(x))) i else names(x)[[i]]))
        }
    }
    if (!shiny::is.reactivevalues(values)) return("<not reactive values>")
    fields <- shiny::isolate(shiny::reactiveValuesToList(values))
    for (name in setdiff(names(fields), "current_heatmap_plot")) walk(fields[[name]], name)
    found
}

#' Drive a DA tab to its completion and its interactive volcano: the UI's defaults (as the browser sends them),
#' `run(put)`, the selection, the volcano read unticked, then ticked (a managed page is read again after the flush that
#' delivers it). The page actions (`computeWorkflowOmicsVolcanoPageAction`, in process or in the worker) are counted.
omicDaW3Volcano <- function(setup, run, select) {
    log <- new.env(parent = emptyenv())
    log$notes <- character()
    log$updates <- character()
    log$pending <- list()
    omicDaW1InstallDoubles(log)
    seen <- new.env(parent = emptyenv())
    seen$pages <- character()
    page_action <- get("computeWorkflowOmicsVolcanoPageAction", envir = asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(computeWorkflowOmicsVolcanoPageAction = function(manager, request, variant) {
        seen$pages <- c(seen$pages, request$operation)
        page_action(manager, request, variant)
    }, .package = "MultiScholaR")
    out <- new.env(parent = emptyenv())
    mount <- setup$server(new.env(parent = emptyenv()))
    prefix <- paste0(setup$ns, "-")
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(mount, {
        flush_updates <- function() {
            for (k in seq_len(20L)) {
                if (!length(log$pending)) return(invisible())
                queued <- log$pending
                log$pending <- list()
                sent <- stats::setNames(lapply(queued, `[[`, "value"), vapply(queued, `[[`, "", "id"))
                do.call(session$setInputs, sent[!duplicated(names(sent), fromLast = TRUE)])
            }
        }
        put <- function(inputs) {
            names(inputs) <- ifelse(startsWith(names(inputs), "norm-"), names(inputs), paste0(prefix, names(inputs)))
            do.call(session$setInputs, inputs)
            session$flushReact()
            flush_updates()
        }
        glimma <- function() tryCatch(paste(as.character(output[[paste0(prefix, "volcano_glimma")]]$html), collapse = ""),
            error = function(e) if (inherits(e, c("shiny.silent.error", "shiny.output.cancel"))) "<req>" else paste("<error>", conditionMessage(e)))
        ui_defaults <- omicsUiInputDefaults(setup$ui("x"))
        names(ui_defaults) <- sub("^x-", "", names(ui_defaults))
        put(ui_defaults)
        # GUI audit R5, item 1: the box is ticked by default (user, 2026-11-11), so it is unticked here to show that
        # no page is built or asked for until it is ticked.
        put(list(volcano_interactive = FALSE))
        run(put)
        put(select)
        out$unticked <- glimma()
        out$pages_unticked <- seen$pages
        put(list(volcano_interactive = TRUE))
        for (k in seq_len(3L)) {
            out$ticked <- glimma()
            if (grepl("<iframe", out$ticked, fixed = TRUE)) break
            session$flushReact()
        }
        out$pages <- seen$pages
        out$heavy <- omicDaW3Heavy(session$userData$da)
        out$notes <- log$notes
    }))))
    as.list(out)
}

omicDaW3FeatureRun <- function(put) {
    put(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))
    put(list(run_da_analysis = 1L))
}

omicDaW3TrxRun <- function(put) {
    put(list(`norm-ruv_mode` = "automatic"))
    put(list(`norm-run_normalization` = 1L))
    put(list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))
    put(list(run_da_analysis = 1L))
}

# GUI audit R5, item 1 (volcano default on; user, 2026-11-11): the box is ticked by default for every omic.
test_that("(W3, D3; R5 item 1) lipid's and trx's DA UIs have the interactive volcano ticked", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    for (ui in list(lipid = mod_lipid_da_ui("de"), trx = mod_omic_da_ui("de", omicGuiConfig("transcriptomics")$da))) {
        html <- as.character(htmltools::renderTags(ui)$html)
        expect_match(html, "<input id=\"de-volcano_interactive\" type=\"checkbox\"", fixed = TRUE)
        expect_true(grepl("<input id=\"de-volcano_interactive\"[^>]*checked", html))
        expect_true(omicsUiInputDefaults(ui)[["de-volcano_interactive"]])
    }
})

test_that("(W3) the shared frame's trx UI is W1 (a)'s trx UI", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    expect_true(exists("mod_omic_da_ui", envir = asNamespace("MultiScholaR"), inherits = FALSE))
    if (!exists("mod_omic_da_ui", envir = asNamespace("MultiScholaR"), inherits = FALSE)) return(invisible())
    parts <- omicDaW1UiParts(mod_omic_da_ui("de", omicGuiConfig("transcriptomics")$da))
    for (part in names(omicDaW1FrozenUi$trx)) expect_identical(parts[[part]], omicDaW1FrozenUi$trx[[part]], info = part)
})

test_that("(W3, D3) lipid in process: the volcano is <req> until ticked, then the lipid_volcano_page iframe; the tab holds no state, widget or page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1FeatureSetup("lipid", session_file = FALSE)
    out <- omicDaW3Volcano(setup, omicDaW3FeatureRun, list(volcano_contrast = "KO_vs_WT", volcano_assay = "LCMS_Pos"))
    expect_identical(out$unticked, "<req>")
    expect_identical(out$pages_unticked, character())
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_identical(out$pages, "lipid_volcano_page")
    expect_identical(out$heavy, character())
})

test_that("(W3, D3) lipid managed: the volcano is <req> until ticked, then the worker's lipid_volcano_page iframe; the tab holds no state, widget or page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1FeatureSetup("lipid", session_file = FALSE, managed = TRUE)
    out <- omicDaW3Volcano(setup, omicDaW3FeatureRun, list(volcano_contrast = "KO_vs_WT", volcano_assay = "LCMS_Pos"))
    expect_identical(out$unticked, "<req>")
    expect_identical(out$pages_unticked, character())
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_identical(out$pages, "lipid_volcano_page")
    expect_identical(out$heavy, character())
})

test_that("(W3, D3) trx in process: the volcano is <req> until ticked, then the trx_volcano_page iframe of the contrast's entry; the tab holds no state, widget or page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1TrxSetup()
    out <- omicDaW3Volcano(setup, omicDaW3TrxRun, list(volcano_assay = "counts"))
    expect_identical(out$unticked, "<req>")
    expect_identical(out$pages_unticked, character())
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_match(out$ticked, "Interactive volcano Sera_vs_RPMI", fixed = TRUE)
    expect_identical(out$pages, "trx_volcano_page")
    expect_identical(out$heavy, character())
})

test_that("(W3, F106-05) lipid: Run DA on an owner whose head is its initial state is refused as no data", {
    setup <- omicDaW1FeatureSetup("lipid", state = FALSE, session_file = FALSE)
    omicsTestOwner(workflow = setup$bus(), omic_type = "lipidomics", experiment_paths = list(source_dir = file.path(setup$roots, "source")))
    run <- omicDaW1Drive(setup, list(run_no_data = function(ctx) {
        ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
        ctx$set(run_da_analysis = 1L)
    }))$captures$run_no_data
    expect_identical(run$errors, character())
    expect_identical(run$notes, "[error 5 -] No lipidomics data loaded. Import your data first, or load a filtered session saved earlier.")
    expect_identical(run$tab_status[["differential_analysis"]], "pending")
})

# ------------------------------------------------------------------------------------------------
# W4 (D3, F106-05): metab on the shared frame, written before it (kit-106/w4/test-first.txt). The interactive volcano is
# unticked in metab's UI, `<req>` until ticked, then the binding's `metab_volcano_page` (in process and managed); the tab's
# reactive values hold no state, widget or page bytes. F106-05: an owner whose head is its initial state is refused as no
# data, through the frame's handler.
# ------------------------------------------------------------------------------------------------

# GUI audit R5, item 1 (volcano default on; user, 2026-11-11).
test_that("(W4, D3; R5 item 1) metab's DA UI has the interactive volcano ticked", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    ui <- mod_metab_da_ui("de")
    html <- as.character(htmltools::renderTags(ui)$html)
    expect_match(html, "<input id=\"de-volcano_interactive\" type=\"checkbox\"", fixed = TRUE)
    expect_true(grepl("<input id=\"de-volcano_interactive\"[^>]*checked", html))
    expect_true(omicsUiInputDefaults(ui)[["de-volcano_interactive"]])
})

test_that("(W4, D3) metab in process: the volcano is <req> until ticked, then the metab_volcano_page iframe; the tab holds no state, widget or page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1FeatureSetup("metab", session_file = FALSE)
    out <- omicDaW3Volcano(setup, omicDaW3FeatureRun, list(volcano_contrast = "KO_vs_WT", volcano_assay = "LCMS_Pos"))
    expect_identical(out$unticked, "<req>")
    expect_identical(out$pages_unticked, character())
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_identical(out$pages, "metab_volcano_page")
    expect_identical(out$heavy, character())
})

test_that("(W4, D3) metab managed: the volcano is <req> until ticked, then the worker's metab_volcano_page iframe; the tab holds no state, widget or page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1FeatureSetup("metab", session_file = FALSE, managed = TRUE)
    out <- omicDaW3Volcano(setup, omicDaW3FeatureRun, list(volcano_contrast = "KO_vs_WT", volcano_assay = "LCMS_Pos"))
    expect_identical(out$unticked, "<req>")
    expect_identical(out$pages_unticked, character())
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_identical(out$pages, "metab_volcano_page")
    expect_identical(out$heavy, character())
})

test_that("(W4, F106-05) metab: Run DA on an owner whose head is its initial state is refused as no data", {
    setup <- omicDaW1FeatureSetup("metab", state = FALSE, session_file = FALSE)
    omicsTestOwner(workflow = setup$bus(), omic_type = "metabolomics", experiment_paths = list(source_dir = file.path(setup$roots, "source")))
    run <- omicDaW1Drive(setup, list(run_no_data = function(ctx) {
        ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
        ctx$set(run_da_analysis = 1L)
    }))$captures$run_no_data
    expect_identical(run$errors, character())
    expect_identical(run$notes, "[error 5 -] No metabolomics data loaded. Import your data first, or load a filtered session saved earlier.")
    expect_identical(run$tab_status[["differential_analysis"]], "pending")
})

# ------------------------------------------------------------------------------------------------
# W5 (D3, D5): proteomics' DA UI sections and renders on the shared frame, written before it
# (kit-106/w5/test-first.txt). Its UI from layout data is W1 (a)'s proteomics UI; the interactive volcano is
# unticked, `<req>` until ticked, then its DA-time page (the run plugin publishes it; no page action runs).
# ------------------------------------------------------------------------------------------------

#' Proteomics' run as W1 (b) drives it: the tab opened (the init plugin reads the head), then Run DA.
omicDaW5ProtRun <- function(setup) {
    function(put) {
        setup$tab("da")
        put(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0))
        put(list(run_da_analysis = 1L))
    }
}

# GUI audit R5, item 1 (volcano default on; user, 2026-11-11).
test_that("(W5, D3; R5 item 1) proteomics' DA UI has the interactive volcano ticked", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    ui <- mod_prot_da_ui("differential_expression")
    html <- as.character(htmltools::renderTags(ui)$html)
    expect_match(html, "<input id=\"differential_expression-volcano_interactive\" type=\"checkbox\"", fixed = TRUE)
    expect_true(grepl("<input id=\"differential_expression-volcano_interactive\"[^>]*checked", html))
    expect_true(omicsUiInputDefaults(ui)[["differential_expression-volcano_interactive"]])
})

test_that("(W5) the shared frame's proteomics UI is W1 (a)'s proteomics UI", {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    parts <- omicDaW1UiParts(mod_omic_da_ui("differential_expression", omicGuiConfig("proteomics")$da))
    for (part in names(omicDaW1FrozenUi$prot)) expect_identical(parts[[part]], omicDaW1FrozenUi$prot[[part]], info = part)
})

test_that("(W5, D3) proteomics: after a run with a contrast selected, the volcano is <req> until ticked, then its DA-time page", {
    testthat::skip_if_not_installed("Glimma")
    setup <- omicDaW1ProtSetup()
    out <- omicDaW3Volcano(setup, omicDaW5ProtRun(setup), list(volcano_contrast = "B_vs_A"))
    expect_identical(out$unticked, "<req>")
    expect_match(out$ticked, "<iframe", fixed = TRUE)
    expect_match(out$ticked, "title=\"Interactive volcano B_vs_A\"", fixed = TRUE)
    expect_identical(out$pages, character())
})

test_that("(KIT-106 correction, F106-06) the volcano page's iframe opens no dialog: sandboxed without allow-modals, managed and in process", {
    testthat::skip_if_not_installed("Glimma")
    iframe_tag <- function(html) regmatches(html, regexpr("<iframe[^>]*>", html))
    trx <- omicDaW3Volcano(omicDaW1TrxSetup(), omicDaW3TrxRun, list(volcano_assay = "counts"))
    lipid <- omicDaW3Volcano(omicDaW1FeatureSetup("lipid", session_file = FALSE, managed = TRUE), omicDaW3FeatureRun,
        list(volcano_contrast = "KO_vs_WT", volcano_assay = "LCMS_Pos"))
    for (case in list(list("trx in process", trx, "trx_volcano_page"), list("lipid managed", lipid, "lipid_volcano_page"))) {
        out <- case[[2L]]
        tag <- iframe_tag(out$ticked)
        expect_length(tag, 1L)
        expect_match(tag, "sandbox=\"allow-scripts allow-same-origin allow-downloads\"", fixed = TRUE, info = case[[1L]])
        expect_false(grepl("allow-modals", tag, fixed = TRUE), info = case[[1L]])
        expect_identical(out$pages, case[[3L]], info = case[[1L]])
    }
    # The wait, a message or no page pass unchanged.
    expect_null(omicDaVolcanoPageFrame(NULL))
    wait <- shiny::div(class = "alert alert-info", "Preparing the interactive plot...")
    expect_identical(omicDaVolcanoPageFrame(wait), wait)
})

# ------------------------------------------------------------------------------------------------
# KIT-112 W3 (D3, F112-02): the proteomics DA run plugin dispatches through the omics runner on a managed session.
# The owner, bus and tab are KIT-106 W1's proteomics setup (`omicDaW1ProtSetup`: MCI-009's object on an on-disk DIA
# owner), made before the session so that `omicsManagedChainMocks` (helper-workflow-omics-worker.R) holds the owner:
# each action's request runs through the worker's entry point and the controller's acceptance in this process, and the
# `da_publication` step (KIT-019) is polled, delivered and acknowledged as the browser does (`workflow_ack`).
# Around the chain: the dispatch also checks the real dispatch's gates (`assertDIAExportReady` on the owner, the
# operation's dispatchability and the named-input rule, as `runWorkflowAction` does); the request half (`diaDaRequest`)
# and the runner's installs are counted; the poll can hold an action running or end the publication
# `publication_pending`; the kernel can be forced to fail. Unmanaged, the same fixture runs the plugin in process
# (prot_main and prot_load stay W1 (b)'s frozen captures, above).
# ------------------------------------------------------------------------------------------------

#' Proteomics' managed (or unmanaged) fixture. `full = TRUE` installs the proteomics runner first on another module's
#' scope, as the normalisation tab's server does on a full session (KIT-111; KIT-120: `protNormFrameServer`).
#' @param contrasts The contrasts table.
omicDaK112ProtSetup <- function(contrasts = module_ci_prot_da_contrasts("two_group"), managed = TRUE, full = FALSE,
    env = parent.frame()) {
    root <- normalizePath(withr::local_tempdir(pattern = "kit112-prot-", .local_envir = env))
    paths <- list(source_dir = file.path(root, "source"), da_output_dir = file.path(root, "da_output"),
        publication_graphs_dir = file.path(root, "publication_graphs"))
    for (path in paths) dir.create(path, recursive = TRUE)
    design <- module_ci_prot_da_design()
    rownames(design) <- NULL
    quant <- module_ci_prot_da_table()
    rownames(quant) <- NULL
    object <- module_ci_prot_da_object(design = design, protein_quant_table = quant)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit106-prot", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- paths
    manager$saveState("correlation_filtered", object, list(), "MCI-009 fixture state")
    bus <- shiny::reactiveValues(state_manager = manager, contrasts_tbl = contrasts,
        tab_status = list(normalization = "complete", differential_expression = "pending", enrichment_analysis = "disabled"),
        da_analysis_results_list = NULL, da_ui_params = NULL, uniprot_dat_cln = NULL, state_update_trigger = NULL)
    probe <- new.env()
    probe$installs <- 0L
    probe$requests <- 0L
    probe$runs <- 0L
    if (managed) {
        omicsManagedChainMocks(list(owner = manager, workflow = bus, paths = paths, source_dir = paths$source_dir), probe,
            env = env)
    }
    ns <- asNamespace("MultiScholaR")
    install <- get("installWorkflowOmicsActions", envir = ns)
    request <- get("diaDaRequest", envir = ns)
    dispatch <- get("runWorkflowAction", envir = ns)
    kernel <- get("differentialAbundanceAnalysis", envir = ns)
    testthat::local_mocked_bindings(
        installWorkflowOmicsActions = function(...) {
            runner <- install(...)
            if (!is.null(runner)) probe$installs <- probe$installs + 1L
            runner
        },
        diaDaRequest = function(...) {
            probe$requests <- probe$requests + 1L
            request(...)
        },
        runWorkflowAction = function(operation, input_references, parameters, owner, reservation, completion_context = NULL) {
            assertDIAExportReady(owner$manager)
            assertWorkflowOperationDispatchable(operation)
            assertWorkflowActionInputSelected(operation, owner$manager, input_references)
            probe$parameters[[length(probe$parameters) + 1L]] <- list(operation = operation, names = names(parameters),
                route = parameters$route, input = identical(input_references$state, getWorkflowStateReference(owner$manager)))
            dispatch(operation, input_references, parameters, owner, reservation, completion_context)
        },
        pollWorkflowAction = function(owner) {
            if (isTRUE(probe$hold)) return(list(status = "running"))
            if (isTRUE(probe$pend) && identical(utils::tail(probe$operations, 1L), "da_publication")) {
                probe$pend <- FALSE
                return(list(status = "publication_pending"))
            }
            list(status = "complete")
        },
        differentialAbundanceAnalysis = function(...) {
            if (isTRUE(probe$fail)) stop("forced DA kernel failure (KIT-112 W3)")
            result <- kernel(...)
            # GUI audit A112-03: the kernel's own account of a BH fallback, forced (this fixture's q-values estimate).
            if (isTRUE(probe$fallback)) result$qvalue_warnings <- list(forced = TRUE)
            result
        },
        .package = "MultiScholaR", .env = env)
    tab <- shiny::reactiveVal("qc")
    holder <- new.env(parent = emptyenv())
    server <- function(acc) {
        function(input, output, session) {
            holder$session <- session
            session$userData$dia_capacity_manager <- manager
            if (full) {
                holder$shared <- installWorkflowOmicsActions(session$makeScope("normalization"), bus, "proteomics", "kit106",
                    paths)
                run <- holder$shared$run
                holder$shared$run <- function(...) {
                    probe$runs <- probe$runs + 1L
                    run(...)
                }
            }
            holder$da <- mod_prot_da_server("differential_expression", bus, paths, "proteomics", "kit106",
                selected_tab = function() tab())
            session$userData$da <- holder$da
            holder$runner <- session$userData$workflow_omics_actions[["proteomics"]]
        }
    }
    list(omic = "prot", server = server, ns = "differential_expression", ui = mod_prot_da_ui, bus = function() bus,
        roots = root, files_root = root, tab = tab, probe = if (managed) probe, counts = probe, holder = holder,
        manager = manager)
}

#' The steps of a W3 case, each followed by what the plugin did: the request halves and the shared runner's runs so far,
#' and whether the head holds a DA manifest.
omicDaK112Steps <- function(setup, steps) {
    probe <- setup$counts
    holder <- setup$holder
    lapply(steps, function(step) {
        force(step)
        function(ctx) {
            step(ctx)
            holder$session$flushReact()
            ctx$keep("requests", probe$requests)
            ctx$keep("runs", probe$runs)
            ctx$keep("manifest", !is.null(setup$manager$.context$snapshot$da_results))
        }
    })
}

#' The run click, with the DA UI's inputs.
omicDaK112Run <- function(n) {
    function(ctx) {
        ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
        ctx$set(run_da_analysis = n)
    }
}

#' The browser's acknowledgement of the publication (KIT-037: on its text; the reservation id is the chain's, the
#' content id the step's plot identity).
omicDaK112Ack <- function(holder) {
    function(ctx) ctx$set(workflow_ack = list(request_id = "gui-da_publication",
        content_id = shiny::isolate(holder$da$volcano_plot_identity), plot_ready = TRUE, stable_ms = 200))
}

#' Drive one W3 case on its own fixture (`...`: `omicDaK112ProtSetup`'s arguments); `steps(setup)` gives the named steps.
#' The fixture's mocks and owner live for the drive only, so one block can drive a managed and an unmanaged case.
#' @return `captures`, the fixture's `counts` and `holder`.
omicDaK112Drive <- function(steps, ...) {
    setup <- omicDaK112ProtSetup(..., env = environment())
    list(captures = omicDaW1Drive(setup, omicDaK112Steps(setup, steps(setup)))$captures, counts = setup$counts,
        holder = setup$holder)
}

#' Two contrasts on MCI-009's two groups.
omicDaK112TwoContrasts <- function() {
    data.frame(contrasts = c("groupB-groupA", "groupA-groupB"), full_format = c("B_vs_A=groupB-groupA", "A_vs_B=groupA-groupB"),
        friendly_names = c("B_vs_A", "A_vs_B"), stringsAsFactors = FALSE)
}

#' The fields a managed run shares with the same run in process: the outputs' values, the selector updates, tab_status,
#' the history, the states, the tab's values (the volcano identity is the managed step's acknowledgement), the
#' manifest's rows and the published files (the store's entries are path-dependent by design, D6).
omicDaK112Shared <- function(capture) {
    tab <- capture$tab
    if (is.character(tab) && "volcano_plot_identity" %in% names(tab)) tab[["volcano_plot_identity"]] <- "<masked>"
    files <- capture$files
    if (is.character(files) && !is.null(names(files))) files <- files[!startsWith(names(files), "<store entries>")]
    list(values = capture$values, updates = capture$updates, tab_status = capture$tab_status, history = capture$history,
        states = capture$states, tab = tab, rows = capture$rows, files = files)
}

omicDaK112Working <- "[default NULL da_working] Running differential abundance analysis..."
omicDaK112RunnerNotes <- c("[default NULL proteomics_action_working] Applying proteomics step ...",
    "remove proteomics_action_working")
omicDaK112PublicationStart <- "[default NULL da_publication] Applying DA publication ..."
omicDaK112PublicationDone <- c("remove da_publication", "[message 5 -] DA publication applied successfully")
# G1-14: this fixture holds no state before normalisation, so writing the results files says why the columns are absent.
omicDaK112NoBefore <- paste("[warning NULL da_before_reason] The results files have no 'log2_before_normalisation' columns: the values before",
    "normalisation are not available for these results. To include them, run the analysis again from the imported data.")
# GUI audit A112-05 (b): what a retry of a pending publication (or of a pending contrast) says.
omicDaK112RetryNote <- paste("[warning 10 -] Retrying the earlier differential abundance run, whose files could not be written, with",
    "that run's settings. Run again afterwards to apply changed settings.")
omicDaK112Steady <- function(setup) list(open = function(ctx) ctx$tab("da"), run = omicDaK112Run(1L),
    ack = omicDaK112Ack(setup$holder))

test_that("KIT-112 W3 (D3): a managed run with one contrast dispatches DA-contrast-output then da_publication and gives the in-process run's manifest, tab and bus", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    managed <- omicDaK112Drive(omicDaK112Steady)$captures
    run <- managed$run
    expect_identical(run$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(run$errors, character(0))
    expect_identical(run$notes, c(omicDaK112Working, omicDaK112RunnerNotes, "remove da_working", omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_identical(run$requests, 1L)
    expect_true(run$manifest)
    expect_identical(managed$ack$notes, omicDaK112PublicationDone)
    expect_identical(managed$ack$operations, character(0))
    # The same run in process: W1 (b)'s prot_main (frozen above) on the same fixture.
    expect_identical(omicDaK112Shared(run), omicDaK112Shared(omicDaW1Frozen[["prot_main"]]$run))
})

test_that("KIT-112 W3 (D3): a managed run with two contrasts dispatches DA-contrast-output twice then da_publication, each with the route on the head, and equals the run in process", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    # The manifests the bus, the tab and the head hold, read while the session lives.
    steps <- function(setup) c(omicDaK112Steady(setup), list(inspect = function(ctx) {
        ctx$keep("bus_manifest", shiny::isolate(setup$bus()$da_analysis_results_list))
        ctx$keep("tab_manifest", shiny::isolate(setup$holder$da$da_results_list))
        ctx$keep("head_manifest", resolveWorkflowStateValue(setup$manager$.context, setup$manager$.context$snapshot$da_results))
    }))
    case <- omicDaK112Drive(steps, omicDaK112TwoContrasts())
    managed <- case$captures
    run <- managed$run
    expect_identical(run$operations, c("DA-contrast-output", "DA-contrast-output", "da_publication"))
    expect_identical(run$notes, c(omicDaK112Working, omicDaK112RunnerNotes, omicDaK112RunnerNotes, "remove da_working",
        omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_identical(run$values[["da_status"]], "[OK] Analysis Complete\n Contrasts analysed: 2\n Results available in all tabs")
    contrasts <- Filter(function(entry) identical(entry$operation, "DA-contrast-output"), case$counts$parameters)
    expect_length(contrasts, 2L)
    for (entry in contrasts) {
        expect_identical(entry$route, "iq")
        expect_true(entry$input)
        expect_identical(entry$names, c("formula", "qvalue", "lfc", "weights", "significance_method", "contrast", "annotations",
            "name", "comparison", "route"))
    }
    manifest <- managed$inspect$bus_manifest
    expect_identical(names(manifest$results), c("groupB-groupA", "groupA-groupB"))
    expect_identical(manifest, managed$inspect$tab_manifest)
    expect_identical(manifest, managed$inspect$head_manifest)
    expect_identical(managed$ack$notes, omicDaK112PublicationDone)
    # The same fixture and steps in process.
    unmanaged <- omicDaK112Drive(omicDaK112Steady, omicDaK112TwoContrasts(), managed = FALSE)$captures
    expect_identical(unmanaged$run$notes, c(omicDaK112Working, omicDaK112NoBefore,
        "[message 5 -] Differential abundance analysis completed successfully!", "remove da_working"))
    # The managed run is captured while its publication still runs: what says so is compared after the acknowledgement.
    running <- c("bar_status", "da_card", "run_da_analysis_why", "load_filtered_session_why")
    settled <- function(capture) {
        shared <- omicDaK112Shared(capture)
        shared$values <- shared$values[setdiff(names(shared$values), running)]
        shared
    }
    expect_identical(settled(run), settled(unmanaged$run))
    expect_identical(managed$ack$values[running], unmanaged$run$values[running])
    expect_match(managed$ack$values[["bar_status"]], "Done", fixed = TRUE)
    expect_identical(unname(managed$ack$values[c("run_da_analysis_why", "load_filtered_session_why")]), c("", ""))
})

test_that("KIT-112 W3 (D3): a worker failure shows the DA error, removes da_working and leaves no manifest; a later click completes", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        fail = function(ctx) {
            setup$counts$fail <- TRUE
            omicDaK112Run(1L)(ctx)
            setup$counts$fail <- FALSE
        },
        retry = omicDaK112Run(2L), ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    fail <- captures$fail
    expect_identical(fail$operations, "DA-contrast-output")
    expect_length(fail$notes, 6L)
    expect_identical(fail$notes[1:3], c(omicDaK112Working, omicDaK112RunnerNotes))
    expect_match(fail$notes[[4L]], "^\\[error 15 -\\] Error applying proteomics step: worker failed: .*forced DA kernel failure")
    expect_match(fail$notes[[5L]], "^\\[error 10 -\\] Error in differential abundance analysis: worker failed: .*forced DA kernel failure")
    expect_identical(fail$notes[[6L]], "remove da_working")
    expect_false(fail$manifest)
    expect_identical(fail$tab, "<unchanged>")
    expect_identical(fail$rows, "<unchanged>")
    expect_identical(fail$tab_status, "<unchanged>")
    retry <- captures$retry
    expect_identical(retry$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(retry$notes, c(omicDaK112Working, omicDaK112RunnerNotes, "remove da_working", omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_true(retry$manifest)
    expect_identical(retry$requests, 2L)
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
    expect_identical(captures$ack$values[["da_status"]], "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs")
})

test_that("KIT-112 W3 (F112-02): a click while the runner's action runs is refused before the request half; the held run then completes", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        held = function(ctx) {
            setup$counts$hold <- TRUE
            omicDaK112Run(1L)(ctx)
        },
        click = omicDaK112Run(2L),
        release = function(ctx) {
            setup$counts$hold <- FALSE
            setup$holder$session$elapse(100)
        },
        ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    expect_identical(captures$held$operations, "DA-contrast-output")
    expect_identical(captures$held$notes, c(omicDaK112Working, omicDaK112RunnerNotes[[1L]]))
    click <- captures$click
    expect_identical(click$operations, character(0))
    expect_identical(click$notes, "[warning NULL da_refused] The differential analysis is already running. Its result will appear on this page.")
    expect_identical(click$requests, 1L)
    expect_identical(click$history, "<unchanged>")
    expect_identical(click$states, "<unchanged>")
    expect_false(click$manifest)
    release <- captures$release
    expect_identical(release$operations, "da_publication")
    expect_identical(release$notes, c(omicDaK112RunnerNotes[[2L]], "remove da_working", omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_true(release$manifest)
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
})

test_that("KIT-112 W3 (F112-02): a click while the publication runs is refused before the request half", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"), run = omicDaK112Run(1L),
        click = function(ctx) {
            ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.01, treat_lfc_cutoff = 0)
            ctx$set(run_da_analysis = 2L)
        },
        ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    expect_identical(captures$run$operations, c("DA-contrast-output", "da_publication"))
    click <- captures$click
    expect_identical(click$operations, character(0))
    expect_identical(click$notes, "[warning NULL da_refused] The differential analysis is already running. Its result will appear on this page.")
    # Nothing committed: the changed q-value's arguments are not on the head.
    expect_identical(click$requests, 1L)
    expect_identical(click$history, "<unchanged>")
    expect_identical(click$states, "<unchanged>")
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
    expect_identical(captures$ack$values[["da_status"]], "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs")
})

test_that("KIT-112 W3 (F112-02): a click while the publication holds a pending retry retries it without recomputing the contrasts", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        pending = function(ctx) {
            setup$counts$pend <- TRUE
            omicDaK112Run(1L)(ctx)
        },
        retry = omicDaK112Run(2L), ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    pending <- captures$pending
    expect_identical(pending$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(pending$notes, c(omicDaK112Working, omicDaK112RunnerNotes, "remove da_working", omicDaK112PublicationStart,
        "remove da_publication", paste("[error 15 -] Error applying DA publication: the result was saved, but its tables and",
            "figures could not be written to the project folder. Press the button again to write them; the step is not run",
            "again.")))
    expect_true(pending$manifest)
    retry <- captures$retry
    expect_identical(retry$operations, "da_publication")
    # GUI audit A112-05 (b): the retry says that it keeps the earlier run's settings.
    expect_identical(retry$notes, c(omicDaK112Working, omicDaK112RetryNote, "remove da_working", omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_identical(retry$requests, 1L)
    expect_identical(retry$history, "<unchanged>")
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
    expect_identical(captures$ack$values[["da_status"]], "[OK] Analysis Complete\n Contrasts analysed: 1\n Results available in all tabs")
})

# ------------------------------------------------------------------------------------------------
# GUI audit R2 (2026-11-11), A112-05 / P-39: the click guards of the managed DA run.
# ------------------------------------------------------------------------------------------------

#' A step run with the poll ending every action `publication_pending` (its files could not be written).
omicDaAuditPending <- function(setup, step) {
    function(ctx) testthat::with_mocked_bindings({
        step(ctx)
        setup$holder$session$flushReact()
    }, pollWorkflowAction = function(owner) list(status = "publication_pending"), .package = "MultiScholaR")
}

test_that("GUI audit A112-05 (a): a DA click while the shared runner holds another tab's pending publication is refused before the request half", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        # Another proteomics tab's action on the shared runner; its dispatch is not what is tested.
        other = omicDaAuditPending(setup, function(ctx) testthat::with_mocked_bindings(
            shiny::isolate(setup$holder$shared$run(list(protNormManagedAction("pearson-pairs", list(), NULL, NULL,
                function(result) NULL)))),
            runWorkflowAction = function(...) "wfx-other-tab", .package = "MultiScholaR")),
        held = function(ctx) ctx$keep("retrying", shiny::isolate(setup$holder$runner$retrying())),
        click = omicDaK112Run(1L))
    captures <- omicDaK112Drive(steps, full = TRUE)$captures
    expect_identical(captures$other$operations, "pearson-pairs")
    expect_true(captures$held$retrying)
    click <- captures$click
    expect_identical(click$operations, character(0))
    expect_identical(click$notes, c(omicDaK112Working, paste("[warning 10 -] An earlier proteomics step (pearson-pairs) could not",
        "write its files. Press that step's button again, then run the differential abundance analysis."), "remove da_working"))
    expect_identical(click$requests, 0L)
    expect_identical(click$history, "<unchanged>")
    expect_identical(click$states, "<unchanged>")
    expect_false(click$manifest)
})

test_that("GUI audit A112-05 (a): a DA click while the runner holds this tab's own pending contrast retries it with the earlier request", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        pending = omicDaAuditPending(setup, omicDaK112Run(1L)),
        retry = function(ctx) {
            ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.01, treat_lfc_cutoff = 0)
            ctx$set(run_da_analysis = 2L)
        },
        ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    expect_identical(captures$pending$operations, "DA-contrast-output")
    expect_identical(captures$pending$requests, 1L)
    retry <- captures$retry
    expect_identical(retry$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(retry$requests, 1L)
    expect_identical(retry$notes[1:2], c(omicDaK112Working, omicDaK112RetryNote))
    expect_true(retry$manifest)
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
})

test_that("GUI audit A112-05 (c): a pending publication is retried with its own parameters when the annotations changed since", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        pending = function(ctx) {
            setup$counts$pend <- TRUE
            omicDaK112Run(1L)(ctx)
        },
        retry = function(ctx) {
            bus <- setup$bus()
            bus$uniprot_dat_cln <- data.frame(Entry = "P00001", gene_names = "GENE1", stringsAsFactors = FALSE)
            omicDaK112Run(2L)(ctx)
        },
        ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    retry <- captures$retry
    expect_identical(retry$operations, "da_publication")
    expect_identical(retry$notes, c(omicDaK112Working, omicDaK112RetryNote, "remove da_working", omicDaK112PublicationStart, omicDaK112NoBefore))
    expect_identical(retry$requests, 1L)
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
})

test_that("GUI audit A112-05 (c): a pending publication whose state was superseded is dropped, and the next click runs afresh", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    steps <- function(setup) list(open = function(ctx) ctx$tab("da"),
        pending = function(ctx) {
            setup$counts$pend <- TRUE
            omicDaK112Run(1L)(ctx)
        },
        superseded = function(ctx) testthat::with_mocked_bindings({
            omicDaK112Run(2L)(ctx)
            setup$holder$session$flushReact()
        }, resumeWorkflowAction = function(owner, request_id) cli::cli_abort("publication belongs to a superseded state",
            class = "workflow_execution_stale"), .package = "MultiScholaR"),
        fresh = omicDaK112Run(3L), ack = omicDaK112Ack(setup$holder))
    captures <- omicDaK112Drive(steps)$captures
    superseded <- captures$superseded
    expect_identical(superseded$operations, "da_publication")
    expect_identical(utils::tail(superseded$notes, 1L), paste("[error 15 -] Error applying DA publication: the earlier publication",
        "belongs to a superseded state and was dropped; run the step again"))
    expect_identical(superseded$requests, 1L)
    fresh <- captures$fresh
    expect_identical(fresh$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(fresh$requests, 2L)
    expect_identical(captures$ack$notes, omicDaK112PublicationDone)
})

test_that("KIT-112 W3 (D3): the plugin mounted alone on a managed session installs one runner; on a full session it reuses the normalisation's; unmanaged none", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    alone <- omicDaK112Drive(omicDaK112Steady)
    captures <- alone$captures
    expect_identical(alone$counts$installs, 1L)
    expect_true(is.environment(alone$holder$runner))
    expect_identical(captures$run$operations, c("DA-contrast-output", "da_publication"))
    full <- omicDaK112Drive(omicDaK112Steady, full = TRUE)
    captures <- full$captures
    expect_identical(full$counts$installs, 1L)
    expect_identical(full$holder$runner, full$holder$shared)
    expect_identical(captures$run$runs, 1L)
    expect_identical(captures$run$operations, c("DA-contrast-output", "da_publication"))
    unmanaged <- omicDaK112Drive(omicDaK112Steady, managed = FALSE)
    captures <- unmanaged$captures
    expect_identical(unmanaged$counts$installs, 0L)
    expect_null(unmanaged$holder$runner)
    expect_true(captures$run$manifest)
})

# GUI audit R1, A112-03 (a) (F112-01): a contrast that fell back to BH is reported on the managed path as in process,
# with the in-process warning, from the manifest the publication step delivers.
test_that("GUI audit A112-03: a managed run whose contrast fell back to BH shows the in-process run's fallback warning", {
    skip_if_not_installed("Glimma")
    skip_if_not(workflowOwnerCapable())
    # KIT-268 (VAL-312, VAL-351): the fixture has one contrast (B_vs_A), which falls back (the probe forces the warning on its
    # entry): exactly one notice naming it on each route, built from the shared text so the wording pass changes one place.
    text <- get0("daQvalueFallbackText", asNamespace("MultiScholaR"), inherits = FALSE)
    fallback <- if (is.function(text)) paste0("[warning NULL -] ", text("B_vs_A", NA_character_)) else "<absent>"
    # KIT-325 (VAL-714): the notice applies when Storey's q-value decides, so this run asks for it (under the default, BH
    # decides and the fallback changed no call).
    steps <- function(setup) {
        setup$counts$fallback <- TRUE
        list(open = function(ctx) ctx$tab("da"), run = function(ctx) {
            ctx$set(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, da_significance_method = "storey")
            ctx$set(run_da_analysis = 1L)
        }, ack = omicDaK112Ack(setup$holder))
    }
    shown <- function(captures) sum(unlist(lapply(captures, `[[`, "notes")) == fallback)
    unmanaged <- omicDaK112Drive(steps, managed = FALSE)$captures
    expect_identical(shown(unmanaged), 1L)
    managed <- omicDaK112Drive(steps)$captures
    expect_identical(managed$run$operations, c("DA-contrast-output", "da_publication"))
    expect_identical(shown(managed), 1L)
    # No fallback, no warning, on either path.
    expect_identical(shown(omicDaK112Drive(omicDaK112Steady)$captures), 0L)
    expect_identical(shown(omicDaK112Drive(omicDaK112Steady, managed = FALSE)$captures), 0L)
})

# ------------------------------------------------------------------------------------------------
# A run that gives no result after one that did: the earlier results stay, and the status says whose they are until the
# next successful run.
# ------------------------------------------------------------------------------------------------

omicDaRefusedRun <- function(case, env = parent.frame()) {
    spec <- omicDaW1CaseSpec(case, env)
    run <- spec$steps$run
    kept <- new.env(parent = emptyenv())
    bad <- function(ctx) {
        bus <- ctx$bus()
        kept$contrasts <- shiny::isolate(bus$contrasts_tbl)
        refused <- kept$contrasts[1L, , drop = FALSE]
        refused$contrasts <- "groupMissing-groupNone"
        if ("friendly_names" %in% names(refused)) refused$friendly_names <- "Missing_vs_None"
        if ("full_format" %in% names(refused)) refused$full_format <- "Missing_vs_None=groupMissing-groupNone"
        bus$contrasts_tbl <- refused
        ctx$set(run_da_analysis = 2L)
    }
    good <- function(ctx) {
        bus <- ctx$bus()
        bus$contrasts_tbl <- kept$contrasts
        ctx$set(run_da_analysis = 3L)
    }
    before <- spec$steps[seq_len(match("run", names(spec$steps)))]
    omicDaW1Drive(spec$setup, c(before, list(refused = bad, again = good)))$captures
}

for (case in c("lipid_main", "metab_main", "trx_main", "prot_main")) {
    local({
        name <- case
        test_that(paste("a refused run keeps the earlier results and says so until the next successful run:", name), {
            skip_if_not_installed("Glimma")
            captures <- omicDaRefusedRun(name)
            status <- function(step) paste(captures[[step]]$values[["da_status"]], collapse = "\n")
            line <- "The last run was refused: "
            expect_no_match(status("run"), line, fixed = TRUE)
            expect_match(status("refused"), "Analysis Complete", fixed = TRUE)
            expect_match(status("refused"), line, fixed = TRUE)
            expect_match(status("refused"), "The results shown are from the earlier analysis (", fixed = TRUE)
            expect_match(status("refused"), "FDR threshold 0.05", fixed = TRUE)
            expect_identical(captures$refused$values[["da_status"]] == captures$run$values[["da_status"]], FALSE)
            expect_no_match(status("again"), line, fixed = TRUE)
        })
    })
}

test_that("a refused first run gives the reason alone, and a session load forgets it", {
    captures <- omicDaW1Case("lipid_invalid_preflight")$captures
    status <- paste(captures$run_invalid$values[["da_status"]], collapse = "\n")
    expect_match(status, "The last run was refused: The comparison 'groupMISSING-groupWT'", fixed = TRUE)
    expect_no_match(status, "earlier analysis", fixed = TRUE)
})

test_that("a comparison naming a term the model lacks is named in the reason", {
    contrasts <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA"), friendly_names = c("B vs A", "C vs A"),
        stringsAsFactors = FALSE)
    reason <- daRunReason("object 'groupC' not found", contrasts, "~ 0 + group")
    expect_match(reason, "the comparison C vs A needs 'groupC', and the model (formula ~ 0 + group) has no term of that name",
        fixed = TRUE)
    expect_identical(daRunReason("object 'x' not found", contrasts), "object 'x' not found")
    expect_identical(daRunReason("disk full", contrasts), "disk full")
})

test_that("the line about a refused run goes when the data it was about changes", {
    bus <- shiny::reactiveValues(state_manager = NULL, state_update_trigger = NULL)
    signature <- list("store", "history", "tables")
    testthat::local_mocked_bindings(daRunSignature = function(workflowData) signature, .package = "MultiScholaR")
    shiny::testServer(function(input, output, session) {
        tab <- omicDaTabState()
        registerDaRunRefusalReset(tab, bus)
        session$userData$tab <- tab
    }, {
        tab <- session$userData$tab
        noteDaRunRefusal(tab, bus, "no contrasts")
        bus$state_update_trigger <- 1
        session$flushReact()
        expect_false(is.null(daRunState(tab)$refusal))
        signature <<- list("store", "another history", "tables")
        bus$state_update_trigger <- 2
        session$flushReact()
        expect_null(daRunState(tab)$refusal)
    })
})

test_that("starting the analysis again or an Undo leaves no line about a refused run and no earlier results", {
    tab <- omicDaPluginTabState()
    setDaRunState(tab, "refusal", list(reason = "x", signature = list(NULL)))
    setDaRunState(tab, "shown", list(formula = "~ 0 + group", q = 0.05))
    shiny::isolate({
        tab$da_results_list <- list(schema = "dia.da_results.v1", comparisons_generated = TRUE)
        tab$session_filled <- list(da_q_val_thresh = 0.1)
        restartOmicDaState(tab)
        # the new import that started the analysis again still knows which boxes a session load filled
        expect_identical(tab$session_filled, list(da_q_val_thresh = 0.1))
        expect_null(daRunState(tab)$refusal)
        expect_null(daRunState(tab)$shown)
        expect_null(tab$da_results_list)
    })
})

test_that("a new import and an Undo forget which comparisons were not tested", {
    said <- "The comparison B_vs_A was not tested: no sample is in group B."
    for (omic in c("lipidomics", "proteomics")) {
        workflow <- shiny::reactiveValues(state_manager = NULL, tab_status = list(), config_list = list())
        server <- function(input, output, session) {
            session$userData$tab <- mod_omic_da_server("de", workflow, list(), omic, "x", omicGuiConfig(omic)$da)
        }
        key <- omicGuiConfig(omic)$da$status_key
        utils::capture.output(shiny::testServer(server, {
            session$flushReact()
            ns <- session$makeScope("de")
            for (event in list(list(analysis_restart = 1L), list(analysis_undone = list(count = 1L, steps = key)))) {
                omicDaNotTested(ns)(said)
                expect_identical(shiny::isolate(omicDaNotTestedHeld(ns)()), said, info = omic)
                workflow[[names(event)]] <- event[[1L]]
                session$flushReact()
                expect_identical(shiny::isolate(omicDaNotTestedHeld(ns)()), character(), info = paste(omic, names(event)))
            }
        }))
    }
})

test_that("a session load forgets which comparisons were not tested, and a refused load changes nothing", {
    said <- "The comparison B_vs_A was not tested: no sample is in group B."
    held <- function() {
        session <- shiny::getDefaultReactiveDomain()
        session$userData[[grep("daNotTested$", ls(session$userData), value = TRUE)[[1L]]]]
    }
    seed <- function(ctx) {
        value <- held()
        value(said)
    }
    look <- function(ctx) ctx$keep("not_tested", shiny::isolate(held()()))
    run <- function(setup, load) omicDaW1Drive(setup, list(seed = seed, load = load, look = look))$captures
    env <- environment()
    feature <- omicDaW1FeatureSteps("main")$load
    prot <- omicDaW1ProtSteps("load")$load
    for (case in list(
        list(name = "lipidomics, loaded", setup = omicDaW1FeatureSetup("lipid", env = env), load = feature, left = character()),
        list(name = "lipidomics, refused", setup = omicDaW1FeatureSetup("lipid",
            session_assays = c("LCMS_Pos", "LCMS_Neg"), env = env), load = feature, left = said),
        list(name = "proteomics, loaded", setup = omicDaW1ProtSetup(state = FALSE, session_file = TRUE, env = env),
            load = prot, left = character()),
        list(name = "proteomics, refused", setup = omicDaW1ProtSetup(state = FALSE, env = env), load = prot, left = said))) {
        expect_identical(run(case$setup, case$load)$look$not_tested, case$left, info = case$name)
    }
})

# ------------------------------------------------------------------------------------------------
# The numbers on the finished card are those of the result table. These guard the page's numbers whatever the stored
# records say. RNA's Run button is read where the bus is reactive (the managed fixture).
# ------------------------------------------------------------------------------------------------

omicDaCardPlain <- function(html) trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", html)))

# One run, then the card and the result the tab holds.
omicDaCardRun <- function(case) {
    spec <- omicDaW1CaseSpec(case, environment())
    seen <- new.env()
    steps <- c(spec$steps[intersect(names(spec$steps), c("norm", "open", "load", "run", "run_no_contrasts"))], list(card = function(ctx) {
        seen$card <- omicDaCardPlain(ctx$read("da_card")$html)
        seen$results <- ctx$results()
        # the proteomics owner lives only as long as the session
        if (identical(spec$setup$omic, "prot")) {
            seen$table <- as.data.frame(readDIAResultPage(seen$results, seen$results$contrasts$friendly_names[[1L]],
                limit = 10000, manager = shiny::isolate(spec$setup$bus()$state_manager))$data)
        }
    }))
    omicDaW1Drive(spec$setup, steps)
    list(card = seen$card, results = seen$results, table = seen$table)
}

for (case in c("lipid_main", "metab_main", "trx_main")) {
    local({
        name <- case
        test_that(sprintf("the finished card's up and down counts are the result table's: %s", name), {
            run <- omicDaCardRun(name)
            long <- run$results[[grep("_long$", names(run$results))[[1L]]]]
            assays <- names(run$results$significant_counts)
            counted <- lapply(stats::setNames(assays, assays), function(assay) {
                table <- if ("assay" %in% names(long)) long[long$assay == assay, ] else long
                list(up = sum(table$significant == "Up", na.rm = TRUE), down = sum(table$significant == "Down", na.rm = TRUE),
                    ns = sum(table$significant == "NS", na.rm = TRUE))
            })
            expect_equal(run$results$significant_counts, counted)
            cat("\nDACARD", name, run$card, "| rows", nrow(long), "| ns", vapply(counted, `[[`, 1, "ns"), "\n")
            # the numbers as they are shown today: a change of any of them is a change of results
            shown <- if (identical(name, "trx_main")) "counts: 13 up, 23 down" else
                "LCMS_Pos: 5 up, 3 down. GCMS: 5 up, 3 down"
            expect_match(run$card, shown, fixed = TRUE)
            for (assay in assays) {
                expect_match(run$card, sprintf("%s: %d up, %d down", assay, counted[[assay]]$up, counted[[assay]]$down),
                    fixed = TRUE)
            }
        })
    })
}

for (case in c("prot_main", "prot_load", "prot_no_contrasts")) {
    local({
        name <- case
        test_that(sprintf("the finished card's counts are the full result table's: %s", name), {
            skip_if_not(workflowOwnerCapable())
            run <- omicDaCardRun(name)
            contrast <- run$results$contrasts$friendly_names[[1L]]
            table <- run$table
            q <- table[[daSignificanceColumn(daResultsSignificanceMethod(run$results))]]
            up <- sum(q < 0.05 & table$log2FC > 0, na.rm = TRUE)
            down <- sum(q < 0.05 & table$log2FC < 0, na.rm = TRUE)
            cat("\nDACARD", name, run$card, "| table", nrow(table), up, down,
                guiEntryDigest(table[order(table[[1L]]), ]), "\n")
            expect_match(run$card, paste0(contrast, ": Total proteins: ", nrow(table), "; "), fixed = TRUE)
            expect_match(run$card, sprintf(": %d; Up-regulated: %d; Down-regulated: %d", up + down, up, down), fixed = TRUE)
            # the numbers as they are shown today: a change of any of them is a change of results
            if (name %in% c("prot_main", "prot_load")) {
                expect_match(run$card, "B_vs_A: Total proteins: 6; ", fixed = TRUE)
                expect_match(run$card, ": 4; Up-regulated: 3; Down-regulated: 1", fixed = TRUE)
            }
            if (identical(name, "prot_no_contrasts")) {
                expect_match(run$card, "A_vs_B: Total proteins: 6; ", fixed = TRUE)
                expect_match(run$card, ": 4; Up-regulated: 1; Down-regulated: 3", fixed = TRUE)
            }
        })
    })
}

test_that("after a finished RNA run, Run does not ask for the normalisation", {
    captures <- omicDaW1Case("trx_managed")$captures
    expect_false(grepl("Run the normalisation first", captures$run$values[["run_da_analysis_why"]], fixed = TRUE))
})
