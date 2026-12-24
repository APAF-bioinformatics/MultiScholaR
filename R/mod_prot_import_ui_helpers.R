# KIT-250: the organism dialog's texts (drafts; the owner sets the final wording, VAL-41).
PROT_IMPORT_ORGANISM_CANCELLED_TEXT <- paste(
  "Import not finished: no organism was chosen. Press 'Process Imported Data' again and choose the organism in the",
  "window that follows, or untick 'Mixed species FASTA' and enter the organism yourself."
)
PROT_IMPORT_ORGANISM_WAITING_TEXT <- "Choose the organism in the window to finish the import."
# The Cancel warning's fixed id: one copy at a time, removed when the next import starts (KIT-175's pattern).
PROT_IMPORT_ORGANISM_CANCELLED_ID <- "prot_import_organism_cancelled"

PROT_IMPORT_UNKNOWN_FORMAT_TEXT <- "Choose the format of your file under 'Override detected format' before importing."

buildProtImportStatusUi <- function(isProcessing, dataTbl, dataFormat, dataType, waitingForOrganism = FALSE,
                                    organismUnconfirmed = FALSE, importError = NULL) {
  errorBox <- if (!is.null(importError)) shiny::tags$div(class = "alert alert-danger", importError)

  if (isProcessing) {
    return(shiny::tags$div(
      class = "alert alert-info",
      shiny::tags$strong("Processing..."),
      " Please wait while data is being imported and validated."
    ))
  }

  # KIT-250: with 'Mixed species FASTA' the import is finished only when the organism is confirmed.
  if (isTRUE(waitingForOrganism)) {
    return(shiny::tags$div(class = "alert alert-info", PROT_IMPORT_ORGANISM_WAITING_TEXT))
  }
  if (isTRUE(organismUnconfirmed)) {
    return(shiny::tags$div(class = "alert alert-warning", PROT_IMPORT_ORGANISM_CANCELLED_TEXT))
  }

  # A project opened from a saved design folder has a table but imported no search result: no box for it.
  if (!is.null(dataTbl) && !is.null(dataFormat)) {
    success <- shiny::tags$div(
      class = "alert alert-success",
      shiny::tags$strong("[OK] Data imported successfully!"),
      shiny::tags$br(),
      paste("Format:", dataFormat, "| Type:", dataType),
      shiny::tags$br(),
      OMIC_IMPORT_NEXT_STEP_TEXT # KIT-385 (DRAFT)
    )
    # The plain success box when there is nothing to add (its output is unchanged).
    if (is.null(errorBox)) return(success)
    return(shiny::tagList(errorBox, success))
  }

  errorBox
}

buildProtImportDataSummaryUi <- function(dataTbl, setupImportLog, organismPending = FALSE) {
  shiny::req(dataTbl)
  shiny::req(setupImportLog)

  summaryInfo <- setupImportLog

  listItems <- list(
    shiny::tags$li(paste("Data format:", toupper(summaryInfo$detected_format))),
    shiny::tags$li(paste("Data type:", summaryInfo$data_type)),
    shiny::tags$li(paste("Total rows:", format(summaryInfo$n_rows, big.mark = ","))),
    shiny::tags$li(paste("Number of runs:", summaryInfo$n_runs)),
    shiny::tags$li(paste("Number of protein groups:", format(summaryInfo$n_proteins, big.mark = ",")))
  )

  if (!is.null(summaryInfo$n_peptides) && !is.na(summaryInfo$n_peptides)) {
    listItems <- append(listItems, list(
      shiny::tags$li(paste("Number of peptides:", format(summaryInfo$n_peptides, big.mark = ",")))
    ))
  }

  # KIT-250: no organism is shown before one is confirmed in the organism dialog.
  organismLine <- if (isTRUE(organismPending)) {
    "Organism: not confirmed"
  } else {
    paste("Organism:", summaryInfo$organism, "(taxon:", summaryInfo$taxon_id, ")")
  }
  listItems <- append(listItems, list(shiny::tags$li(organismLine)))
  # KIT-345 (VAL-835; DRAFT): the organism is the unchecked default.
  if (!isTRUE(organismPending) && identical(summaryInfo$organism_source, "default") && isTRUE(as.numeric(summaryInfo$taxon_id) == 9606)) {
    listItems <- append(listItems, list(shiny::tags$li(
      class = "text-warning", style = "font-weight: bold;", PROT_IMPORT_ORGANISM_DEFAULT_WARNING)))
  }

  shiny::tags$div(
    class = "well",
    shiny::h4("Data Summary"),
    do.call(shiny::tags$ul, listItems)
  )
}

buildProtImportFormatDetectionUi <- function(detectedFormat, formatConfidence, detectionError = NULL) {
  shiny::req(detectedFormat)

  confidenceColor <- if (formatConfidence >= 0.8) {
    "success"
  } else if (formatConfidence >= 0.5) {
    "warning"
  } else {
    "danger"
  }

  formatDisplay <- switch(detectedFormat,
    "diann" = "DIA-NN",
    "spectronaut" = "Spectronaut DIA",
    "fragpipe" = "FragPipe LFQ",
    "maxquant" = "MaxQuant LFQ",
    "pd_tmt" = "Proteome Discoverer TMT",
    "unknown" = "Unknown format"
  )

  shiny::tags$div(
    class = paste("alert", paste0("alert-", confidenceColor)),
    shiny::tags$strong("Detected format: "),
    formatDisplay,
    shiny::tags$br(),
    shiny::tags$small(
      paste0("Confidence: ", round(min(formatConfidence, 1) * 100), "%") # KIT-345 (P20): never above 100%
    ),
    if (identical(detectedFormat, "unknown") && !is.null(detectionError)) {
      shiny::tagList(shiny::tags$br(), shiny::tags$small(paste0("Reason: ", detectionError)))
    }
  )
}

buildProtImportFormatSpecificOptionsUi <- function(format, ns, psmInfo = NULL, psmRollup = NULL) {
  shiny::req(format)

  switch(format,
    "diann" = shiny::tagList(
      shiny::h5("DIA-NN Specific Options"),
      # KIT-118: the "Use Precursor.Normalised values" checkbox is gone: it changed nothing in the
      # analysis, which reads both columns whatever it said.
      shiny::helpText(paste("Both DIA-NN quantity columns are read. Protein quantification (IQ) and",
        "the technical-replicate imputation use Precursor.Quantity; the peptide filters and limpa use",
        "Precursor.Normalised."))
    ),
    "spectronaut" = shiny::tagList(
      shiny::h5("Spectronaut Specific Options"),
      shiny::radioButtons(ns("spectronaut_quantity"),
        "Quantity type:",
        choices = c("PG.Quantity" = "pg",
          "PEP.Quantity" = "pep"),
        selected = "pg"
      )
    ),
    "fragpipe" = shiny::tagList(
      shiny::h5("FragPipe LFQ Options"),
      shiny::checkboxInput(ns("fragpipe_use_maxlfq"),
        "Use MaxLFQ intensities",
        value = TRUE
      )
    ),
    "maxquant" = shiny::tagList(
      shiny::h5("MaxQuant LFQ Options"),
      shiny::checkboxInput(ns("maxquant_use_lfq"),
        "Use LFQ intensities",
        value = TRUE
      ),
      shiny::checkboxInput(ns("maxquant_filter_contaminants"),
        "Filter contaminants",
        value = TRUE
      )
    ),
    "pd_tmt" = if (is.null(psmInfo)) {
      shiny::tags$div(
        class = "alert alert-warning",
        "Format-specific options not available"
      )
    } else {
      buildProtImportPsmBox(ns, psmInfo, psmRollup)
    },
    shiny::tags$div(
      class = "alert alert-warning",
      "Format-specific options not available"
    )
  )
}

# KIT-302 (VAL-593): the confirmation box of a Proteome Discoverer PSM export. The wording is the owner's draft
# (KIT-302 section 6); the roll-up starts only from the box's one button.
buildProtImportPsmBox <- function(ns, psmInfo, psmRollup = NULL) {
  count_text <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  found <- if (!is.na(psmInfo$n_matches %||% NA_real_)) {
    sprintf(" We found %s matches from %s TMT experiments.", count_text(psmInfo$n_matches), count_text(psmInfo$n_plexes))
  } else {
    ""
  }
  if (isTRUE(psmInfo$too_large)) {
    return(shiny::tags$div(
      class = "alert alert-warning",
      shiny::h5("Peptide-spectrum match export"),
      shiny::p(paste0("This Excel file is larger than 25 MB, which is too large to read as a peptide-spectrum match ",
        "table. In Proteome Discoverer, export the PSMs table as tab-separated text and import that file instead."))
    ))
  }
  # After an import the box shows the options that were used, so that the counts below it and the inputs agree.
  used <- psmRollup$options
  shiny::tags$div(
    class = "alert alert-info",
    shiny::h5("Peptide-spectrum match export"),
    shiny::p(paste0(
      "This file lists peptide-spectrum matches: one row for each match between a measured spectrum and a peptide, ",
      "not one row for each protein. MultiScholaR can combine the matches into one value per protein and TMT channel. ",
      "Your file is not changed.", found
    )),
    shiny::p("How the matches are combined:"),
    shiny::tags$ol(
      shiny::tags$li("Matches with a q-value above the confidence cut-off, and matches with no q-value, are left out."),
      shiny::tags$li("Matches that Proteome Discoverer marked as rejected are left out."),
      shiny::tags$li("Matches that could belong to more than one protein are left out."),
      shiny::tags$li(paste0(
        "When one spectrum has more than one match, the spectrum is left out if the matches name different proteins, ",
        "otherwise the first one is used."
      )),
      shiny::tags$li("Optional: matches with a high isolation interference are left out (chosen below)."),
      shiny::tags$li("A match is used only if all of its TMT channels have a measured value."),
      shiny::tags$li("The protein value for each channel is the sum of the channel values of its remaining matches.")
    ),
    shiny::p(paste0(
      "Each spectrum file is treated as its own experiment unless you give a table that says which files belong together."
    )),
    shiny::numericInput(ns("psm_q_threshold"), "Confidence cut-off (largest q-value kept)",
      value = used$q_threshold %||% 0.01, min = 0.0001, max = 1, step = 0.001),
    shiny::radioButtons(ns("psm_interference"), "Isolation interference",
      choices = c(
        "Do not leave out any matches" = "none",
        "Leave out matches with an isolation interference above 50 %" = "50",
        "Leave out matches with an isolation interference above 30 %" = "30"
      ),
      selected = if (is.null(used$interference_cut) || is.na(used$interference_cut)) "none" else
        as.character(used$interference_cut)),
    shiny::fileInput(ns("psm_mapping_standard"),
      "Optional: table that says which spectrum files belong together (columns spectrum_file and plex)",
      accept = c(".tsv", ".csv", ".txt")),
    shiny::p(paste0(
      "Requiring all channels to have a value keeps the matches that were measured well in every channel. ",
      "Proteins that are mostly seen at low abundance may have fewer matches or be missing."
    )),
    shiny::actionButton(ns("psm_confirm"), "Combine the matches and import", class = "btn-primary"),
    buildProtImportPsmCountsUi(psmRollup)
  )
}

#' The result of a PSM roll-up in plain words (the owner's draft of KIT-302 section 6), from the stored counts.
#' @param rollup The reader's `psm_rollup` element (`options`, `counts`).
#' @noRd
formatProtImportPsmNotice <- function(rollup) {
  counts <- rollup$counts
  total <- counts[counts$plex == "total", , drop = FALSE]
  n <- function(step) total$n[total$step == step]
  f <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  experiments <- sum(counts$step == "matches_in" & counts$plex != "total")
  left_out <- c(
    sprintf("%s with a q-value above the cut-off", f(n("removed_r2_q_above"))),
    sprintf("%s with no q-value", f(n("removed_r2_no_q"))),
    sprintf("%s marked as rejected", f(n("removed_r3_rejected"))),
    sprintf("%s that could belong to more than one protein", f(n("removed_r4_shared"))),
    sprintf("%s because one spectrum had matches to different proteins", f(n("removed_r5_different_accessions"))),
    sprintf("%s repeated matches of one spectrum to the same protein", f(n("removed_r5_same_accession"))),
    if (!is.na(rollup$options$interference_cut)) {
      sprintf("%s with an isolation interference above %s %%", f(n("removed_r7_interference")),
        f(rollup$options$interference_cut))
    },
    sprintf("%s because at least one channel had no value", f(n("removed_r8_channel_missing")))
  )
  paste0(
    sprintf("Of %s matches, %s were used. Left out: %s. %s proteins in %d experiments.", f(n("matches_in")),
      f(n("matches_kept")), paste(left_out, collapse = "; "), f(n("proteins_out")), experiments),
    if (isTRUE(rollup$options$q_column_present)) {
      sprintf(" Confidence cut-off used: %s.", f(rollup$options$q_threshold))
    } else {
      " The file has no Percolator q-Value column, so no q-value filter was applied."
    },
    if (identical(rollup$options$plex_assignment, "mapping table")) {
      " The experiments were set by the table you gave."
    }
  )
}

buildProtImportPsmCountsUi <- function(rollup) {
  if (is.null(rollup)) return(NULL)
  counts <- rollup$counts
  wide <- stats::reshape(counts, idvar = "step", timevar = "plex", direction = "wide")
  names(wide) <- sub("^n\\.", "", names(wide))
  shiny::tagList(
    shiny::p(formatProtImportPsmNotice(rollup)),
    shiny::tags$table(
      class = "table table-condensed",
      shiny::tags$thead(shiny::tags$tr(lapply(names(wide), shiny::tags$th))),
      shiny::tags$tbody(lapply(seq_len(nrow(wide)), function(i) {
        shiny::tags$tr(lapply(wide[i, ], function(cell) shiny::tags$td(as.character(cell))))
      }))
    )
  )
}
