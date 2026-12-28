# F-04 (export-logging-fixes-1206 audit): in the app the logger uses the paste formatter (setup_shiny_logger), so a
# glue-style message such as log_info("Created {path}") printed "{path}" and lost the value. Every such call is now built
# with sprintf. Synthetic values only; the source files are read from the package's R/ folder.

f04_r_dir <- function() {
    dir <- testthat::test_path("..", "..", "R")
    testthat::skip_if_not(dir.exists(dir), "package R/ sources are not available")
    dir
}

f04_glue_pattern <- "(?<!\\{)\\{[^{}]+\\}(?!\\})"

# Every logger::log_*() call in one source file, as a call object.
f04_log_calls <- function(path) {
    pd <- utils::getParseData(parse(path, keep.source = TRUE, encoding = "UTF-8"))
    if (is.null(pd)) return(list())
    fn <- pd[pd$token == "SYMBOL_FUNCTION_CALL" & grepl("^log_(trace|debug|info|success|warn|error|fatal)$", pd$text), ]
    lapply(fn$parent, function(id) {
        call_id <- pd$parent[pd$id == id]
        parse(text = utils::getParseText(pd, call_id), keep.source = FALSE)[[1L]]
    })
}

# The calls of one file whose message is a string literal with a {placeholder} (nothing interpolates it under paste).
f04_literal_placeholders <- function(path) {
    keep <- vapply(f04_log_calls(path), function(cl) {
        args <- as.list(cl)[-1L]
        args <- args[!nzchar(names(args) %||% rep("", length(args)))]
        any(vapply(args, function(a) is.character(a) && grepl(f04_glue_pattern, a, perl = TRUE), logical(1L)))
    }, logical(1L))
    sum(keep)
}

# The app's logger configuration (setup_shiny_logger: paste formatter, simple layout), writing into `collected$lines`.
# The threshold is lowered to TRACE so that the debug calls are seen as well.
f04_capture_app_logging <- function(collected, frame = parent.frame()) {
    withr::defer({
        logger::log_appender(logger::appender_console)
        logger::log_layout(logger::layout_simple)
        logger::log_formatter(logger::formatter_glue)
        logger::log_threshold(logger::INFO)
        logger::delete_logger_index(index = 2)
    }, envir = frame)
    setup_shiny_logger()
    logger::log_appender(function(lines) collected$lines <- c(collected$lines, lines))
    logger::log_threshold(logger::TRACE)
}

# The logger's default outside the app (notebooks, headless workflow units, tests): the glue formatter.
f04_capture_glue_logging <- function(collected, frame = parent.frame()) {
    withr::defer({
        logger::log_appender(logger::appender_console)
        logger::log_layout(logger::layout_simple)
        logger::log_formatter(logger::formatter_glue)
        logger::log_threshold(logger::INFO)
    }, envir = frame)
    logger::log_appender(function(lines) collected$lines <- c(collected$lines, lines))
    logger::log_layout(logger::layout_simple)
    logger::log_formatter(logger::formatter_glue)
    logger::log_threshold(logger::INFO)
}

f04_cases <- list(
    list(file = "func_general_filemgmt_path_helpers.R", marker = "Found project paths using key",
        values = list(key = "SENT_KEY"), expect = "SENT_KEY"),
    list(file = "func_general_filemgmt_report_render_helpers.R", marker = "Failed to render R Markdown report",
        values = list(e = simpleError("SENT_RENDER_ERROR")), expect = "SENT_RENDER_ERROR"),
    list(file = "func_general_filemgmt_results_summary_helpers.R", marker = "Created results_summary_dir as it was missing",
        values = list(current_paths = list(results_summary_dir = "SENT_DIR")), expect = "SENT_DIR"),
    list(file = "func_lipid_s4_normalization_methods.R", marker = "Applying between-sample normalization method",
        values = list(normalisation_method_final = "SENT_METHOD"), expect = "SENT_METHOD"),
    list(file = "func_lipid_s4_ruv_control_methods.R", marker = "RUV Grouping Variable",
        values = list(ruv_grouping_variable_final = "SENT_GROUP"), expect = "SENT_GROUP"),
    list(file = "func_lipid_s4_ruv_methods.R", marker = "Num Imputation Components",
        values = list(num_components_to_impute_final = 7L), expect = "Components: 7"),
    list(file = "func_metab_s4_design_control_methods.R", marker = "RUV Grouping Variable",
        values = list(ruv_grouping_variable_final = "SENT_GROUP"), expect = "SENT_GROUP"),
    list(file = "func_metab_s4_ruv_methods.R", marker = "Num Imputation Components",
        values = list(num_components_to_impute_final = 7L), expect = "Components: 7"),
    list(file = "func_metab_s4_transformation_methods.R", marker = "Applying between-sample normalization method",
        values = list(normalisation_method_final = "SENT_METHOD"), expect = "SENT_METHOD"),
    list(file = "func_pept_s4_accession_methods.R", marker = "Aggregation method for duplicate peptides",
        values = list(aggregation_method = "SENT_AGG"), expect = "SENT_AGG"),
    list(file = "func_pept_s4_missingness.R", marker = "Data dimensions",
        values = list(peptide_matrix = matrix(NA_real_, 2L, 3L)), expect = "2 peptides x 3 samples"),
    list(file = "func_pept_s4_norm_methods.R", marker = "Small dataset detected",
        values = list(sample_size = 7L), expect = "n=7"),
    list(file = "func_prot_norm_optimization_helpers.R", marker = "is not a ggplot object",
        values = list(assay_name = "SENT_ASSAY"), expect = "SENT_ASSAY", not_end = " TRUE"),
    list(file = "func_prot_s4_core.R", marker = "Sample ID column",
        values = list(args_list = list(sample_id = "SENT_ID")), expect = "SENT_ID"),
    list(file = "func_prot_s4_missingness.R", marker = "Protein matrix dimensions",
        values = list(protein_matrix = matrix(NA_real_, 4L, 5L)), expect = "4 proteins x 5 samples"),
    list(file = "func_prot_s4_qc_filter_methods.R", marker = "Minimum unique peptides per protein",
        values = list(num_peptides_per_protein_thresh = 5L), expect = "protein: 5"),
    list(file = "mod_integration_coregulation.R", marker = "Co-/anti-regulation table not built",
        values = list(built = simpleError("SENT_BUILT_ERROR")), expect = "SENT_BUILT_ERROR"),
    list(file = "mod_omic_da.R", marker = "replicate-averaging record could not be read",
        values = list(error = simpleError("SENT_RECORD_ERROR")), expect = "SENT_RECORD_ERROR")
)

test_that("F-04: no logger call in the package passes a {placeholder} string literal that the app formatter prints as it is", {
    dir <- f04_r_dir()
    files <- list.files(dir, pattern = "\\.R$", full.names = TRUE)
    counts <- vapply(files, f04_literal_placeholders, integer(1L))
    names(counts) <- basename(files)
    expect_identical(counts[counts > 0L], counts[0L])
})

for (case in f04_cases) {
    local({
        case <- case
        test_that(paste0("F-04: the app log line from ", case$file, " ('", case$marker, "') carries the value, not its {name}"), {
            path <- file.path(f04_r_dir(), case$file)
            calls <- Filter(function(cl) grepl(case$marker, paste(deparse(cl), collapse = " "), fixed = TRUE), f04_log_calls(path))
            expect_gte(length(calls), 1L)
            collected <- new.env()
            collected$lines <- character()
            f04_capture_app_logging(collected)
            env <- list2env(case$values, parent = asNamespace("MultiScholaR"))
            eval(calls[[1L]], env)
            expect_length(collected$lines, 1L)
            expect_false(any(grepl("\\{[A-Za-z_.]", collected$lines)))
            expect_true(any(grepl(case$expect, collected$lines, fixed = TRUE)))
            if (!is.null(case$not_end)) expect_false(any(endsWith(collected$lines, case$not_end)))
        })
    })
}

# A resolved parameter that is NULL or longer than one value is logged in its own validation branch (F-01).
for (omic in c("lipid", "metab")) {
    local({
        omic <- omic
        file <- sprintf("func_%s_s4_ruv_methods.R", omic)
        k_call <- function() {
            calls <- Filter(function(cl) grepl("Invalid K value resolved", paste(deparse(cl), collapse = " "), fixed = TRUE),
                f04_log_calls(file.path(f04_r_dir(), file)))
            expect_gte(length(calls), 1L)
            calls[[1L]]
        }
        test_that(paste0("F-04 C1: ", file, ": an invalid K value of length 2 is logged and skipped under the glue formatter, not an error"), {
            cl <- k_call()
            collected <- new.env()
            collected$lines <- character()
            f04_capture_glue_logging(collected)
            env <- list2env(list(assay_name = "SENT_ASSAY", k_assay = c(1, 2)), parent = asNamespace("MultiScholaR"))
            expect_no_error(eval(cl, env))
            expect_true(any(grepl("Invalid K value resolved (1, 2)", collected$lines, fixed = TRUE)))
        })
        test_that(paste0("F-04 C1: ", file, ": an invalid K value of NULL keeps its reason in the app log line"), {
            cl <- k_call()
            collected <- new.env()
            collected$lines <- character()
            f04_capture_app_logging(collected)
            env <- list2env(list(assay_name = "SENT_ASSAY", k_assay = NULL), parent = asNamespace("MultiScholaR"))
            eval(cl, env)
            expect_true(any(grepl("Invalid K value resolved", collected$lines, fixed = TRUE)))
        })
    })
}
