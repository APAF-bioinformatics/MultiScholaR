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
      shiny::tags$strong("Data imported successfully!"),
      shiny::tags$br(),
      paste("Format:", protImportFormatWords(dataFormat), "| Type:", dataType),
      shiny::tags$br(),
      OMIC_IMPORT_NEXT_STEP_TEXT # KIT-385 (DRAFT)
    )
    # A refused, failed or cancelled import shows its own message alone; the earlier import is still in the summary.
    if (is.null(errorBox)) return(success)
    return(errorBox)
  }

  errorBox
}

buildProtImportDataSummaryUi <- function(dataTbl, setupImportLog, organismPending = FALSE, batchAliased = FALSE) {
  shiny::req(dataTbl)
  shiny::req(setupImportLog)

  summaryInfo <- setupImportLog

  listItems <- list(
    shiny::tags$li(paste("Data format:", protImportFormatWords(summaryInfo$detected_format))),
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
  } else if (protOrganismTaxonUnset(summaryInfo$taxon_id)) {
    "Organism: no taxonomy number entered. Enrichment stays off until you enter one on the Enrichment page. If your proteins have Ensembl identifiers (they start with ENS), enter it there before you press Save Design on the Design page: the number is needed at that step to convert the identifiers to UniProt accessions and to fetch gene names and GO terms." # DRAFT
  } else {
    paste("Organism:", summaryInfo$organism, "(taxon:", summaryInfo$taxon_id, ")")
  }
  listItems <- append(listItems, list(shiny::tags$li(organismLine)))
  source <- if (!isTRUE(organismPending) && length(summaryInfo$organism_source) == 1L) {
    switch(summaryInfo$organism_source, fasta = "taken from the FASTA file", user = "entered by you")
  }
  if (!is.null(source)) listItems <- append(listItems, list(shiny::tags$li(paste("Organism source:", source))))
  # KIT-345 (VAL-835; DRAFT): the organism is the unchecked default.
  if (!isTRUE(organismPending) && identical(summaryInfo$organism_source, "default") && isTRUE(as.numeric(summaryInfo$taxon_id) == 9606)) {
    listItems <- append(listItems, list(shiny::tags$li(
      class = "text-warning", style = "font-weight: bold;", PROT_IMPORT_ORGANISM_DEFAULT_WARNING)))
  }

  shiny::tags$div(
    class = "well",
    shiny::h4("Data Summary"),
    do.call(shiny::tags$ul, listItems),
    buildProtImportQuantityUi(summaryInfo$import_options),
    buildProtImportRowFilterUi(summaryInfo$import_options),
    buildProtImportTmtPlexUi(summaryInfo$tmt_plexes, batchAliased),
    buildProtImportUnusedPlexUi(summaryInfo$tmt_unused_plexes),
    buildProtImportChannelRecordUi(summaryInfo$import_options)
  )
}

#' The quantity a FragPipe or MaxQuant import read; a warning when the ticked quantity was not in the file.
#' @param options The reader's `import_options`, or NULL.
#' @noRd
buildProtImportQuantityUi <- function(options) {
  if (is.null(options$quantity_used)) return(NULL)
  maxquant <- identical(options$format, "maxquant")
  if (options$quantity_used %in% c("lfq", "maxlfq")) {
    return(shiny::tags$p(if (maxquant) "Quantity read: LFQ intensity (normalised by MaxQuant)." else
      "Quantity read: MaxLFQ intensity."))
  }
  read <- if (maxquant) "Quantity read: Intensity (not normalised)." else "Quantity read: Intensity."
  if (!isTRUE(if (maxquant) options$use_lfq else options$use_maxlfq)) return(shiny::tags$p(read))
  shiny::tags$div(class = "alert alert-warning", paste0(read, sprintf(
    " Your file has no %s columns, although 'Use %s' is ticked.",
    if (maxquant) "LFQ intensity" else "MaxLFQ intensity",
    if (maxquant) "LFQ intensities" else "MaxLFQ intensities")))
}

#' How many rows the row filters that are off by default removed; nothing when they were off.
#' @param options The reader's `import_options`, or NULL.
#' @noRd
buildProtImportRowFilterUi <- function(options) {
  line <- function(filter, removed, column) {
    if (is.null(filter)) return(NULL)
    shiny::tags$p(if (isTRUE(filter$column_found)) sprintf("%s removed: %d.", removed, as.integer(filter$rows_removed))
      else sprintf("The file has no '%s' column, so no row was removed for it.", column))
  }
  lines <- list(
    line(options$only_identified_by_site, "Rows marked 'Only identified by site'", "Only identified by site"),
    line(options$fragpipe_contaminants, "Contaminant rows ('Protein' name starting with 'contam_')", "Protein"))
  if (!all(vapply(lines, is.null, logical(1)))) shiny::tagList(lines)
}

#' The TMT plexes of an import: how many, where each batch label came from, and how to take the batch out again.
#' @param plexes A list of `list(batch, file, plex, samples)`, or NULL.
#' @noRd
buildProtImportTmtPlexUi <- function(plexes, batchAliased = FALSE) {
  if (length(plexes) < 2L) return(NULL)
  field <- function(name) vapply(plexes, function(p) as.character(p[[name]])[[1L]], character(1))
  batches <- field("batch")
  one_table <- !anyNA(field("plex")) && length(unique(field("file"))) == 1L
  heading <- if (one_table) {
    sprintf("This file holds %d TMT plexes (%s). Each was entered as the batch of its samples.", length(plexes),
      paste(batches, collapse = ", "))
  } else {
    sprintf("This import holds %d TMT plexes. Each was entered as the batch of its samples.", length(plexes))
  }
  lines <- vapply(plexes, function(p) {
    origin <- if (one_table) "" else paste0(" = ", p$file, if (!is.na(p$plex)) paste0(", ", p$plex))
    count <- if (length(p$samples) == 1L) "1 channel" else
      paste(length(p$samples), "channels")
    paste0("Batch ", p$batch, origin, " (", count, "): ", paste(p$samples, collapse = ", "))
  }, character(1))
  shiny::tags$div(class = "alert alert-warning",
    shiny::tags$strong(heading),
    do.call(shiny::tags$ul, lapply(lines, shiny::tags$li)),
    if (isTRUE(batchAliased)) shiny::tags$p(shiny::tags$strong(paste("In your saved design the groups and the batches",
      "cannot be separated (for example, each group is in its own plex), so a difference between groups could be a",
      "plex difference and the batch cannot be part of the model."))),
    paste("Check them in Design, Assign Metadata. The batch is part of the default model when it can be",
      "separated from your groups. To leave it out, select all samples there, empty the box 'Batch, plate or plex' and",
      "press 'Assign batch'."))
}

#' One line for a channel column that cannot be read as it is.
#' @noRd
protImportChannelLine <- function(channel) {
  sprintf("'%s' (%s): %s; values in %s of %s rows", channel$column, channel$file, channel$reason,
    format(channel$rows_with_values, big.mark = ","), format(channel$rows, big.mark = ","))
}

#' The question before an import with channels that cannot be read as they are, or with the same channels and sample
#' names over several F numbers.
#' @param channels `inspectPdTmtChannels()`'s value. @param ns The module's namespace function.
#' @noRd
buildProtImportChannelModal <- function(channels, ns) {
  n <- length(channels$columns)
  different <- "Different samples (several plexes)"
  same <- "The same samples, measured several times"
  repeats <- if (length(channels$repeated_plexes)) {
    sprintf(paste0("%s hold the same channels with the same sample names (every channel of one is also in another). ",
      "These may be separate plexes with general sample names, or the same samples measured several times (fractions or repeat injections): the headings cannot ",
      "tell. What do they hold?"), paste(channels$repeated_plexes, collapse = ", "))
  }
  if (!n) {
    return(shiny::modalDialog(
      title = "The same channels and sample names in several F numbers",
      shiny::p(repeats),
      shiny::p("Nothing is imported until you choose."),
      footer = shiny::tagList(
        shiny::actionButton(ns("tmt_repeats_different"), different),
        shiny::actionButton(ns("tmt_repeats_same"), same),
        shiny::actionButton(ns("tmt_cancel_channels"), "Cancel", class = "msr-cancel")),
      easyClose = FALSE))
  }
  others <- n - channels$unnamed
  keep <- if (channels$can_keep) shiny::actionButton(ns("tmt_keep_channels"), paste0(
    sprintf(if (channels$unnamed == 1L) "Keep %d unnamed channel under its channel name" else
      "Keep %d unnamed channels under their channel names", channels$unnamed),
    if (others > 0L) sprintf(", without the other %d", others) else ""), class = "btn-primary")
  shiny::modalDialog(
    title = sprintf("%d channel column(s) cannot be read as they are", n),
    shiny::p("A channel that holds values is probably a real sample. Nothing is imported until you choose."),
    do.call(shiny::tags$ul, lapply(channels$columns, function(x) shiny::tags$li(protImportChannelLine(x)))),
    lapply(channels$single_channel_plexes, shiny::p),
    if (!is.null(repeats)) shiny::radioButtons(ns("tmt_repeats"), repeats,
      choiceNames = list(different, same), choiceValues = list("different_samples", "same_samples"),
      selected = character(0)),
    footer = shiny::tagList(
      keep,
      if (channels$can_drop) shiny::actionButton(ns("tmt_drop_channels"), "Import without these channels"),
      shiny::actionButton(ns("tmt_cancel_channels"), "Cancel", class = "msr-cancel")),
    easyClose = FALSE)
}

#' What the user's answer kept under a channel name or left out, on the Data Summary.
#' @param options The import's `import_options`.
#' @noRd
buildProtImportChannelRecordUi <- function(options) {
  kept <- unlist(options$channels_kept_without_sample_name)
  left <- options$channels_left_out
  if (!length(kept) && !length(left)) return(NULL)
  shiny::tags$div(class = "alert alert-warning",
    if (length(kept)) shiny::tags$p(sprintf(paste0("Kept under the channel name, because there was no sample name, as ",
      "you chose: %s. Give each its group in Design Matrix."), paste(kept, collapse = ", "))),
    if (length(left)) shiny::tagList(
      shiny::tags$strong(sprintf("Left out of this import, as you chose: %d channel column(s).", length(left))),
      do.call(shiny::tags$ul, lapply(left, function(x) shiny::tags$li(protImportChannelLine(x))))))
}

#' F numbers that were seen in a file's headings but not entered as the batch.
#' @param unused A list of `list(file, f_numbers)`, or NULL.
#' @noRd
buildProtImportUnusedPlexUi <- function(unused) {
  if (!length(unused)) return(NULL)
  lines <- lapply(unused, function(x) {
    why <- if (isTRUE(x$unnumbered)) "but some channel columns carry none" else
      "but none of them covers two or more channels"
    shiny::tags$p(sprintf("The column headings of %s carry %d different F numbers (%s), %s, so they were not entered as the batch.",
      x$file, length(x$f_numbers), paste(x$f_numbers, collapse = ", "), why))
  })
  shiny::tags$div(class = "alert alert-warning", lines, shiny::tags$p(paste("If your samples were measured in separate",
    "TMT plexes, enter the plex as the batch in Design, Assign Metadata.")))
}

#' The format card: judged by what the format's reader needs from the column names, not by a score.
#' @param missing `protImportMissingColumns()`'s value; `psm` marks a peptide-spectrum match table.
#' @noRd
buildProtImportFormatDetectionUi <- function(detectedFormat, formatConfidence, detectionError = NULL,
                                             missing = character(), psm = FALSE, problem = NULL) {
  shiny::req(detectedFormat)

  usable <- !identical(detectedFormat, "unknown") && !length(missing) && is.null(problem)

  formatDisplay <- switch(detectedFormat,
    "diann" = "DIA-NN",
    "spectronaut" = "Spectronaut DIA",
    "fragpipe" = "FragPipe LFQ",
    "maxquant" = "MaxQuant LFQ",
    "pd_tmt" = "Proteome Discoverer TMT",
    "unknown" = "Unknown format"
  )

  columns <- switch(detectedFormat,
    "diann" = "it has the columns 'Protein.Group', 'Stripped.Sequence' and 'Run'",
    "spectronaut" = "it has the columns 'PG.ProteinGroups', 'PG.Quantity' and 'R.FileName'",
    "pd_tmt" = "it has a protein accession column and 'Abundance:' columns",
    "fragpipe" = "it has a protein ID column and 'Intensity' columns",
    "maxquant" = "its column names match",
    "")
  table_name <- switch(detectedFormat,
    "diann" = "a DIA-NN report", "spectronaut" = "a Spectronaut report",
    "pd_tmt" = "a Proteome Discoverer TMT table", "fragpipe" = "a FragPipe table",
    "maxquant" = "a MaxQuant proteinGroups table", "")
  body <- if (identical(detectedFormat, "unknown")) {
    list(shiny::tags$strong("Detected format: "), formatDisplay, shiny::tags$br(),
      shiny::tags$small("Choose another file, or choose the format under 'Override detected format'."))
  } else if (isTRUE(psm)) {
    list("This file looks like a Proteome Discoverer table of peptide-spectrum matches.",
      if (!is.null(problem)) shiny::tagList(shiny::tags$br(), problem))
  } else if (!is.null(problem) && !length(missing)) {
    list(sprintf("This file looks like %s.", table_name), shiny::tags$br(), problem)
  } else if (usable) {
    list(sprintf("This file looks like %s (%s).", table_name, columns))
  } else {
    list(sprintf("This file looks like %s, but it lacks %s. Choose another file, or the right format under 'Override detected format'.",
      table_name, paste(missing, collapse = " and ")))
  }

  shiny::tags$div(
    class = paste("alert", if (usable) "alert-success" else "alert-danger"),
    body,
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
        "the imputation from technical replicates use Precursor.Quantity; the peptide filters and limpa use",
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
      ),
      shiny::helpText(paste("Reads the 'MaxLFQ Intensity' columns when the file has them; untick to read the plain",
        "'Intensity' columns.")),
      shiny::checkboxInput(ns("fragpipe_filter_contaminants"), "Remove contaminant rows", value = FALSE),
      shiny::helpText(paste("Off: contaminant rows stay in the data. On: rows whose 'Protein' name starts with 'contam_'",
        "(FragPipe's mark) are removed.")),
      shiny::helpText("A change here takes effect when you press 'Process Imported Data' again.")
    ),
    "maxquant" = shiny::tagList(
      shiny::h5("MaxQuant LFQ Options"),
      shiny::checkboxInput(ns("maxquant_use_lfq"),
        "Use LFQ intensities",
        value = TRUE
      ),
      shiny::helpText(paste("Recommended. LFQ intensities are normalised between samples by MaxQuant; untick to read",
        "the plain 'Intensity' columns.")),
      shiny::checkboxInput(ns("maxquant_filter_contaminants"),
        "Filter contaminants",
        value = TRUE
      ),
      shiny::helpText("Removes the rows marked '+' under 'Potential contaminant' or 'Reverse' (decoys)."),
      shiny::checkboxInput(ns("maxquant_filter_site"), "Remove rows marked 'Only identified by site'", value = FALSE),
      shiny::helpText("Off: these rows stay in the data."),
      shiny::helpText("A change here takes effect when you press 'Process Imported Data' again.")
    ),
    "pd_tmt" = if (is.null(psmInfo)) {
      shiny::helpText(paste("Proteome Discoverer protein table: no options to set. The 'Abundance:' columns are read,",
        "and a value of 0 is read as not measured."))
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
    shiny::helpText("A number above 0 and at most 1. Usual value 0.01."),
    shiny::uiOutput(ns("psm_q_note")),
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
    omicActionWhyUi(ns("psm_confirm")),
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

#' "Which file do I need?" for the proteomics routes. DRAFT wording.
#' @noRd
protImportFileHelpUi <- function(id = NULL) {
  omicImportFileHelpUi(id = id,
    paste("DIA-NN: choose the main report, report.parquet (DIA-NN 1.9 and later) or report.tsv, one row per precursor",
      "and run. Do not choose report.pg_matrix.tsv or report.pr_matrix.tsv."),
    paste("Proteome Discoverer TMT: export the Proteins table (one row per protein) with the columns 'Accession' and",
      "'Abundance: ...'. The columns 'Abundances (Normalized)' and 'Abundances (Grouped)' are not used. One file per",
      "plex: put the files in one .zip. The PSMs table also works; MultiScholaR then combines the matches into protein",
      "values."),
    paste("Label-free: MaxQuant proteinGroups.txt (from the combined/txt folder) or FragPipe combined_protein.tsv (from",
      "the results folder). Not the peptide or evidence tables."),
    paste("Spectronaut: a report with the columns 'PG.ProteinGroups', 'PG.Quantity', 'PG.Qvalue' and 'R.FileName', with",
      "protein quantities. Peptide quantities ('PEP.Quantity') cannot be analysed yet."))
}

#' The sample names of the imported table, as the import recorded them; NULL when it recorded none.
#' @noRd
protImportSampleNames <- function(workflowData) {
  tryCatch({
    manager <- workflowData$state_manager
    if (inherits(manager, "DIAStateAdapter")) as.character(getDIAImportMetadata(manager)$samples[[1L]])
  }, error = function(error) NULL)
}

#' The words of a DIA-NN, TMT or label-free workflow type.
#' @noRd
protImportRouteWords <- function(type) {
  if (length(type) != 1L) return(NULL)
  switch(type, DIA = "DIA, iq MaxLFQ", DIA_LIMPA = "DIA with limpa", TMT = "TMT", LFQ = "Label-free (LFQ)", type)
}

#' The columns of the file that the import read, under the file's own headings; NULL where they are not known.
#' @param headers The file's column headings. @param format The imported format.
#' @param options The reader's `import_options`, or NULL.
#' @noRd
protImportFileColumns <- function(headers, format, options = NULL) {
  present <- function(...) intersect(c(...), headers)
  several <- function(start = "", end = "") sprintf("the '%s...%s' columns", start, end)
  columns <- switch(as.character(format)[1L],
    diann = if (all(c("Protein.Group", "Stripped.Sequence", "Run") %in% headers)) present("Protein.Group",
      "Stripped.Sequence", "Run", "Precursor.Quantity", "Precursor.Normalised", "Q.Value", "PG.Q.Value"),
    spectronaut = if (all(c("PG.ProteinGroups", "PG.Quantity", "R.FileName") %in% headers))
      present("PG.ProteinGroups", "R.FileName", "PG.Quantity", "PG.Qvalue"),
    pd_tmt = {
      id <- present("Accession", "Master.Protein.Accessions", "Master Protein Accessions")
      if (length(id) && any(startsWith(headers, "Abundance: "))) c(id[[1L]], several("Abundance: "))
    },
    maxquant = {
      dotted <- normaliseMaxQuantColumnNames(headers)
      id <- headers[match(c("Majority.protein.IDs", "Protein.IDs", "Protein.Ids", "Protein ID"), dotted)]
      id <- id[!is.na(id)]
      start <- switch(options$quantity_used %||% "", lfq = "LFQ intensity ", intensity = "Intensity ")
      if (length(id) && !is.null(start) && any(startsWith(headers, start))) c(id[[1L]],
        headers[dotted %in% c("Gene.names", "Protein.names")], several(start),
        headers[dotted %in% c(options$flags_filtered,
          if (isTRUE(options$only_identified_by_site$column_found)) "Only.identified.by.site")])
    },
    fragpipe = {
      names <- tolower(headers)
      id <- headers[match(c("protein id", "protein.id", "protein_id", "protein"), names)]
      id <- id[!is.na(id)]
      end <- switch(options$quantity_used %||% "", maxlfq = "MaxLFQ Intensity", intensity = "Intensity")
      if (length(id) && !is.null(end) && any(endsWith(names, tolower(end)))) c(id[[1L]], several(end = end),
        if (isTRUE(options$fragpipe_contaminants$column_found)) setdiff(present("Protein"), id[[1L]]))
    })
  if (length(columns)) paste(columns, collapse = ", ")
}

#' What the card says was read from the imported file, beside the Data Summary.
#' @param columns `protImportFileColumns()` of the imported file; NULL leaves the row out.
#' @noRd
buildProtImportReadFactsUi <- function(workflowData, columns = NULL) {
  if (is.null(workflowData$data_tbl)) return(NULL)
  omicImportFactsUi(list(
    "Workflow of this project" = protImportRouteWords(tryCatch(workflowData$state_manager$workflow_type,
      error = function(error) NULL)),
    "Columns read" = columns,
    "Samples" = omicImportSamplesFact(protImportSampleNames(workflowData))
  ))
}

#' Why the confidence cut-off of a peptide-spectrum match import cannot be used, or NULL.
#' @noRd
protImportPsmCutoffProblem <- function(value) {
  if (!is.null(value)) omicNumberProblem(value, above = 0, at_most = 1)
}

#' Said when the limpa package is missing.
#' @noRd
protImportNoLimpaText <- function(import) {
  label <- names(import$route_choice)[match(import$default_route, import$route_choice)]
  sprintf(paste("The limpa route is not available in this installation (the limpa package is missing). Choose '%s', or",
    "ask your administrator to install limpa."), label)
}

#' A detected format as words.
#' @noRd
protImportFormatWords <- function(format) {
  words <- c(diann = "DIA-NN", spectronaut = "Spectronaut", fragpipe = "FragPipe", maxquant = "MaxQuant",
    pd_tmt = "Proteome Discoverer TMT")
  if (length(format) == 1L && format %in% names(words)) words[[format]] else toupper(format)
}
