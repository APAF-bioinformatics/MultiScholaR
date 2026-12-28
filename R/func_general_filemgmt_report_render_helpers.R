#' @title Download Report Template from GitHub
#' @description Downloads a report template from the MultiScholaR GitHub repository
#'              and caches it locally for future use.
#' @param omic_type Character string, the omic type (e.g., "proteomics")
#' @param rmd_filename Character string, the template filename (e.g., "DIANN_limpa_report.rmd")
#' @return Character string, path to the downloaded/cached template file
#' @keywords internal
downloadReportTemplate <- function(omic_type, rmd_filename) {
    # Create cache directory using tools (base R, no extra dependencies)
    if (requireNamespace("rappdirs", quietly = TRUE)) {
        cache_base <- rappdirs::user_cache_dir("MultiScholaR")
    } else {
        # Fallback to temp directory if rappdirs not available
        cache_base <- file.path(tempdir(), "MultiScholaR_cache")
    }

    cache_dir <- file.path(cache_base, "report_templates", omic_type, "report")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

    # Local cache file path
    cached_file <- file.path(cache_dir, rmd_filename)

    # If already cached and less than 7 days old, return it
    if (file.exists(cached_file)) {
        file_age_days <- as.numeric(difftime(Sys.time(), file.info(cached_file)$mtime, units = "days"))
        if (file_age_days < 7) {
            logger::log_info(sprintf("Using cached template: %s", cached_file))
            return(cached_file)
        } else {
            logger::log_info("Cached template is older than 7 days, re-downloading...")
        }
    }

    # GitHub URL (raw content from main branch)
    github_url <- sprintf(
        "https://raw.githubusercontent.com/APAF-bioinformatics/MultiScholaR/main/Workbooks/%s/report/%s",
        omic_type, rmd_filename
    )

    logger::log_info(sprintf("Downloading template from GitHub: %s", github_url))

    # Download
    tryCatch(
        {
            download.file(github_url, cached_file, mode = "wb", quiet = TRUE)
            logger::log_info(sprintf("Successfully downloaded template to: %s", cached_file))
            return(cached_file)
        },
        error = function(e) {
            rlang::abort(paste0(
                "Failed to download template '", rmd_filename, "' from GitHub.\n",
                "URL: ", github_url, "\n",
                "Error: ", e$message
            ))
        }
    )
}

##################################################################################################################
#' @export
#' @importFrom rlang abort
#' @importFrom tools file_path_sans_ext
RenderReport <- function(omic_type,
                         experiment_label,
                         rmd_filename = "DIANN_report.rmd",
                         project_dirs_object_name = "project_dirs",
                         output_format = NULL) {

    # --- Validate Inputs ---
    if (missing(omic_type) || !is.character(omic_type) || length(omic_type) != 1 || omic_type == "") {
        rlang::abort("`omic_type` must be a single non-empty character string.")
    }
    if (missing(experiment_label) || !is.character(experiment_label) || length(experiment_label) != 1 || experiment_label == "") {
        rlang::abort("`experiment_label` must be a single non-empty character string.")
    }
    if (!is.character(rmd_filename) || length(rmd_filename) != 1 || rmd_filename == "") {
        rlang::abort("`rmd_filename` must be a single non-empty character string.")
    }


    # --- Retrieve Paths from Global Project Directories Object ---
    # Use the new helper function with automatic fallback
    current_paths <- tryCatch(
        {
            getProjectPaths(
                omic_type = omic_type,
                experiment_label = experiment_label,
                project_dirs_object_name = project_dirs_object_name
            )
        },
        error = function(e) {
            rlang::abort(paste0("Failed to get project paths: ", e$message))
        }
    )


    if (!is.list(current_paths) ||
        is.null(current_paths$base_dir) || # Need base_dir to find the template Rmd
        is.null(current_paths$results_summary_dir)) {
        rlang::abort(paste0("Essential paths (base_dir, results_summary_dir) missing from project_dirs"))
        rlang::abort(paste0("Essential paths (base_dir, results_summary_dir) missing from project_dirs"))
    }


    # --- Determine the source Rmd template directory (e.g., scripts/proteomics) ---
    # This logic mirrors part of setupDirectories to find the correct unlabelled script source leaf.
    omic_script_template_leaf <- switch(omic_type,
        proteomics = "proteomics",
        metabolomics = "metabolomics",
        transcriptomics = "transcriptomics",
        lipidomics = "lipidomics",
        integration = "integration",
        {
            rlang::abort(paste0("Internal error: Unrecognised omic_type ", sQuote(omic_type), " for Rmd template path construction."))
        }
    )

    rmd_template_dir <- file.path(current_paths$base_dir, "scripts", omic_script_template_leaf)
    rmd_input_path <- file.path(rmd_template_dir, rmd_filename)


    if (!file.exists(rmd_input_path)) {
        rlang::abort(paste0(
            "R Markdown template file not found at the expected location: ", sQuote(rmd_input_path),
            ". This should be in the general scripts/<omic_type> directory (e.g., scripts/proteomics)."
        ))
    }

    # --- Construct Output Path (in the labelled results_summary directory) ---
    output_file_basename <- paste0(
        tools::file_path_sans_ext(rmd_filename),
        "_", omic_type,
        "_", experiment_label
    )

    output_ext <- ".docx" # Default
    if (!is.null(output_format)) {
        if (output_format == "word_document" || grepl("word", output_format, ignore.case = TRUE)) {
            output_ext <- ".docx"
        } else if (output_format == "html_document" || grepl("html", output_format, ignore.case = TRUE)) {
            output_ext <- ".html"
        } else if (grepl("pdf", output_format, ignore.case = TRUE)) {
            output_ext <- ".pdf"
        }
    }

    output_file_path <- file.path(current_paths$results_summary_dir, paste0(output_file_basename, output_ext))


    logger::log_info("Attempting to render report:")
    logger::log_info(sprintf("- Rmd Source (Template): %s", rmd_input_path))
    logger::log_info(sprintf("- Output File: %s", output_file_path))
    logger::log_info(sprintf("- Params: omic_type=\'%s\', experiment_label=\'%s\'", omic_type, experiment_label))

    # Read study_parameters.txt to extract workflow_name and timestamp
    params_path <- file.path(current_paths$source_dir, "study_parameters.txt")
    if (file.exists(params_path)) {
        lines <- readLines(params_path)
        workflow_name_line <- grep("Workflow Name:", lines, value = TRUE)
        timestamp_line <- grep("Timestamp:", lines, value = TRUE)
        workflow_name <- if (length(workflow_name_line) > 0) trimws(sub("Workflow Name:", "", workflow_name_line[1])) else "Unknown Workflow"
        timestamp <- if (length(timestamp_line) > 0) trimws(sub("Timestamp:", "", timestamp_line[1])) else format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    } else {
        workflow_name <- "Unknown Workflow"
        timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    }


    # --- Render the Report ---
    message(sprintf("         input = %s", rmd_input_path))
    message(sprintf("         output_file = %s", output_file_path))
    message(sprintf("         output_format = %s", ifelse(is.null(output_format), "NULL (using Rmd default)", output_format)))

    rendered_path <- tryCatch(
        {
            rmarkdown::render(
                input = rmd_input_path,
                params = list(
                    omic_type = omic_type,
                    experiment_label = experiment_label,
                    workflow_name = workflow_name,
                    timestamp = timestamp
                ),
                output_file = output_file_path,
                output_format = output_format, # Pass this along; if NULL, Rmd default is used
                # KIT-065: a clean environment whose parent is the package namespace, so the templates' setup chunk finds
                # getProjectPaths() whether or not the package is attached (the kit launches the app unattached; the GUI
                # report step failed with "getProjectPaths function not found"); global objects such as project_dirs
                # remain visible through the namespace's parent chain.
                envir = new.env(parent = asNamespace("MultiScholaR"))
            )
        },
        error = function(e) {
            print(e)
            logger::log_error(sprintf("Failed to render R Markdown report: %s", e$message))
            logger::log_error(sprintf("Input path: %s", rmd_input_path))
            logger::log_error(sprintf("Output path: %s", output_file_path))
            # a caller that listens learns the reason; without one nothing changes
            signalCondition(structure(class = c("multischolar_report_render_failed", "condition"),
                list(message = conditionMessage(e), call = NULL, output_file = output_file_path)))
            NULL # Return NULL on failure
        }
    )


    if (!is.null(rendered_path) && file.exists(rendered_path)) {
        logger::log_info(sprintf("Report successfully rendered to: %s", rendered_path))
    } else {
        logger::log_warn("Report rendering failed or output file not found at expected location.")
    }


    invisible(rendered_path)
}

# ----------------------------------------------------------------------------
# saveListOfPdfs
# ----------------------------------------------------------------------------
#' @export
saveListOfPdfs <- function(list, filename) {
    # start pdf
    cairo_pdf(filename)
    on.exit(dev.off(), add = TRUE) # KIT-064 (roar BUG-22): closed on error too

    # loop
    # purrr::walk( list, print)
    for (p in list) {
        print(p)
    }

    invisible(NULL)
}

# ----------------------------------------------------------------------------
# sourceRmdFileSimple
# ----------------------------------------------------------------------------
## Function to source Rmd files
# https://stackoverflow.com/questions/10966109/how-to-source-r-markdown-file-like-sourcemyfile-r
#' @export
sourceRmdFileSimple <- function(x, ...) {
    source(purl(x, output = tempfile()), ...)
}

# ----------------------------------------------------------------------------
# sourceRmdFile
# ----------------------------------------------------------------------------
#' https://gist.github.com/noamross/a549ee50e8a4fd68b8b1
#' Source the R code from an knitr file, optionally skipping plots
#'
#' @param file the knitr file to source
#' @param skip_plots whether to make plots. If TRUE (default) sets a null graphics device
#'
#' @return This function is called for its side effects
#' @export
sourceRmdFile <- function(file, skip_plots = TRUE) {
    temp <- tempfile(fileext = ".R")
    knitr::purl(file, output = temp)

    if (skip_plots) {
        old_dev <- getOption("device")
        options(device = function(...) {
            grDevices::pdf(NULL, ...)
        })
    }
    source(temp)
    if (skip_plots) {
        options(device = old_dev)
    }
}

# ----------------------------------------------------------------------------
# savePlot
# ----------------------------------------------------------------------------
#' Save a plot in multiple formats
#'
#' This function saves a given plot in multiple specified formats and also save the ggplot object as a rds file.
#'
#' @param plot The plot object to be saved
#' @param base_path The base directory path where the plot will be saved
#' @param plot_name The name to be used for the saved plot files
#' @param formats A vector of file formats to save the plot in (default: c("pdf", "png"))
#' @param width The width of the plot (default: 7)
#' @param height The height of the plot (default: 7)
#' @param ... Additional arguments to be passed to ggsave
#'
#' @return This function is called for its side effects (saving files)
#' @export
#'
#'
savePlot <- function(plot, base_path, plot_name, formats = c("pdf", "png"), width = 7, height = 7, ...) {
    # Always save the RDS (works for both single plots and lists)
    saveRDS(plot, file.path(base_path, paste0(plot_name, ".rds")))

    # Check if plot is a list of plots
    if (is.list(plot) && !inherits(plot, "gg")) {
        # It's a list of plots - save each one individually
        plot_names <- names(plot)
        if (is.null(plot_names)) {
            plot_names <- paste0("plot_", seq_along(plot))
        }

        purrr::walk2(plot, plot_names, function(p, pname) {
            if (inherits(p, "gg")) {
                purrr::walk(formats, function(format) {
                    file_path <- file.path(base_path, paste0(plot_name, "_", pname, ".", format))
                    
                    # Use cairo_pdf for PDF format to avoid font issues on macOS
                    save_device <- format
                    if (format == "pdf") {
                        save_device <- grDevices::cairo_pdf
                    }
                    
                    ggsave(filename = file_path, plot = p, device = save_device, width = width, height = height, ...)
                })
            }
        })
    } else {
        # Single plot - original behavior
        purrr::walk(formats, \(format){
            file_path <- file.path(base_path, paste0(plot_name, ".", format))
            
            # Use cairo_pdf for PDF format to avoid font issues on macOS
            save_device <- format
            if (format == "pdf") {
                save_device <- grDevices::cairo_pdf
            }
            
            ggsave(filename = file_path, plot = plot, device = save_device, width = width, height = height, ...)
        })
    }
}

# ----------------------------------------------------------------------------
# save_plot
# ----------------------------------------------------------------------------
#' Save a plot in multiple formats
#'
#' This function saves a given plot in multiple specified formats and also save the ggplot object as a rds file.
#'
#' @param plot The plot object to be saved
#' @param base_path The base directory path where the plot will be saved
#' @param plot_name The name to be used for the saved plot files
#' @param formats A vector of file formats to save the plot in (default: c("pdf", "png"))
##' @param width The width of the plot (default: 7)
#' @param height The height of the plot (default: 7)
#' @param ... Additional arguments to be passed to ggsave
#'
#' @return This function is called for its side effects (saving files)
#' @export
#'
#'
save_plot <- function(plot, base_path, plot_name, formats = c("pdf", "png"), width = 7, height = 7, ...) {
    savePlot(plot, base_path, plot_name, formats, width, height, ...)
}

# ----------------------------------------------------------------------------
# write_results
# ----------------------------------------------------------------------------
write_results <- function(data, filename) {
    vroom::vroom_write(data, file.path(results_dir, "protein_qc", filename))
}

# ----------------------------------------------------------------------------
# The proteomics reports' enrichment findings
# ----------------------------------------------------------------------------
#' Whether the analysis record beside the report holds an enrichment step: the enrichment was run on the current
#' differential analysis, whether or not it saved any result table.
#' @param source_dir The report's source directory.
#' @return TRUE or FALSE (FALSE also without a record).
#' @noRd
reportEnrichmentRecorded <- function(source_dir) {
    if (is.null(source_dir)) return(FALSE)
    path <- file.path(source_dir, "analysis_record.json")
    if (!file.exists(path)) return(FALSE)
    record <- jsonlite::read_json(path, simplifyVector = FALSE)
    any(vapply(record$steps, function(step) identical(step$operation, "enrichment"), logical(1)))
}

#' The name of the note the copy leaves when the enrichment workbook could not be saved.
#' @noRd
reportEnrichmentNotSavedName <- function(omic_type) sprintf("Pathway_enrichment_results_%s_NOT_SAVED.txt", omic_type)

#' The name of the note the copy leaves when the enrichment's result tables are not in the project.
#' @noRd
reportEnrichmentNotHeldName <- function(omic_type) sprintf("Pathway_enrichment_results_%s_NOT_IN_PROJECT.txt", omic_type)

#' The report's list of the terms this analysis found: the significant terms of each saved result table of the
#' publication folder's enrichment workbook (the current enrichment's tables only), per comparison and direction.
#' No term and no conclusion is printed that the tables do not hold.
#' @param tables_dir The publication folder's `Publication_tables`.
#' @param max_terms Terms shown per list, smallest adjusted p-value (or q-value) first.
#' @param omic_type The omic, part of the workbook's name.
#' @return Markdown text.
#' @noRd
reportEnrichmentFindings <- function(tables_dir, max_terms = 10L, omic_type = "proteomics") {
    workbook <- sprintf("Pathway_enrichment_results_%s.xlsx", omic_type)
    path <- file.path(tables_dir, workbook)
    if (file.exists(file.path(tables_dir, reportEnrichmentNotHeldName(omic_type)))) {
        return(paste("Result tables of this enrichment analysis are not in this project's folder, so they were not copied",
            "and no term is listed here. Run the enrichment analysis again, press 'Copy to Publication Directory', then",
            "make the report again."))
    }
    if (file.exists(file.path(tables_dir, reportEnrichmentNotSavedName(omic_type)))) {
        return(sprintf(paste("The result tables of this enrichment analysis could not be saved into '%s' when the results",
            "were copied, so no term is listed here. Close that file if it is open in another program, press 'Copy to",
            "Publication Directory' again, then make the report again."), workbook))
    }
    # No workbook: the copy writes none when the analysis saved no result table. NULL: a workbook that cannot be read.
    index <- tryCatch(if (!file.exists(path)) data.frame() else {
        sheets <- openxlsx::getSheetNames(path)
        value <- openxlsx::read.xlsx(path, sheet = "Enrichment_Index")
        # A table the copy could not read has its row in the index and no sheet.
        if (is.null(value) || !"Sheet" %in% names(value)) data.frame() else {
            # The note below the index table is read as rows too.
            value <- value[grepl("^Enrich_Sheet[0-9]+$", value$Sheet), , drop = FALSE]
            cbind(value, read = value$Sheet %in% sheets)
        }
    }, error = function(e) NULL)
    # Brackets and colons as character references: backslashed brackets are read as an equation, and "GO:BP" as a link.
    escape <- function(text) {
        text <- gsub("&", "&amp;", as.character(text), fixed = TRUE)
        text <- gsub("([\\\\`*_{}<>#|^~$@])", "\\\\\\1", text)
        text <- gsub("[", "&#91;", text, fixed = TRUE)
        text <- gsub("]", "&#93;", text, fixed = TRUE)
        gsub(":", "&#58;", text, fixed = TRUE)
    }
    count <- function(n, noun) sprintf("%d %s%s", n, noun, if (n == 1L) "" else "s")
    list_text <- function(row) {
        title <- sprintf("**%s, %s:**", escape(row$Contrast),
            switch(row$Direction, up = "up-regulated", down = "down-regulated", "direction not recorded"))
        table <- if (isTRUE(row$read)) tryCatch(openxlsx::read.xlsx(path, sheet = row$Sheet), error = function(e) NULL)
        if (is.null(table) && !isTRUE(row$read)) {
            return(paste(title, "the saved result table could not be read, so no term is listed here."))
        }
        # A table without rows is read as NULL.
        if (is.null(table)) table <- data.frame()
        tested <- if ("family_size" %in% names(table) && nrow(table)) {
            sprintf(" (%s tested)", count(as.integer(table$family_size[[1L]]), "term"))
        } else ""
        if (!"significant" %in% names(table)) {
            return(paste(title, "the saved table does not mark which terms are significant, so none is listed here."))
        }
        found <- table[as.logical(table$significant) %in% TRUE, , drop = FALSE]
        if (!nrow(found)) return(paste0(title, " no term was significant", tested, "."))
        column <- function(names) intersect(names, colnames(found))[1L]
        value <- column(c("p_adjust_family", "qvalue", "p_value"))
        name <- column(c("term_name", "term", "Description"))
        id <- column(c("term_id", "ID"))
        if (!is.na(value)) found <- found[order(found[[value]]), , drop = FALSE]
        shown <- utils::head(found, max_terms)
        label <- if (identical(value, "qvalue")) "q-value" else "adjusted p-value"
        if (is.na(name) && is.na(id)) {
            return(paste0(title, " ", count(nrow(found), "significant term"), tested,
                ". The saved table holds no term name or identifier, so they are not listed here."))
        }
        cell <- function(column, i) {
            text <- if (!is.na(column)) as.character(shown[[column]][[i]])
            if (length(text) && !is.na(text) && nzchar(text)) text
        }
        terms <- vapply(seq_len(nrow(shown)), function(i) {
            number <- if (!is.na(value)) suppressWarnings(as.numeric(shown[[value]][[i]]))
            details <- c(escape(cell(if ("source" %in% names(shown)) "source" else NA_character_, i)),
                escape(cell(id, i)), if (!is.null(number)) paste(label,
                    if (is.na(number)) "not recorded" else format(signif(number, 2))))
            term <- cell(name, i) %||% cell(id, i) %||% "a term without a name or identifier"
            paste0("- ", escape(term), if (length(details)) paste0(" (", paste(details, collapse = ", "), ")"))
        }, character(1))
        paste0(title, sprintf(" %d of %s shown", nrow(shown), count(nrow(found), "significant term")), tested, ".\n\n",
            paste(terms, collapse = "\n"))
    }
    silent <- paste("no term was significant, no protein passed the cutoffs, or a list could not be tested; the saved",
        "results do not say which.")
    if (is.null(index)) {
        return("The saved enrichment result tables of this analysis could not be read, so no term is listed here.")
    }
    if (!nrow(index)) {
        return(paste("No term is listed: this enrichment analysis saved no result table. That happens when", silent))
    }
    lists <- vapply(seq_len(nrow(index)), function(i) list_text(index[i, , drop = FALSE]), character(1))
    paste(c(sprintf(paste("Significant terms in the saved results of this analysis, for each comparison and direction",
        "(at most %d per list, smallest value first):"), as.integer(max_terms)), lists,
        paste("Only lists with a saved result table appear above. A comparison or direction that is missing means that",
            silent),
        sprintf("The %s, with statistics, are in '%s' in the Publication\\_tables folder.",
            if (all(index$read)) "complete result tables" else "result tables that could be read", workbook)),
        collapse = "\n\n")
}
