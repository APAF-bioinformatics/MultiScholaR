updateProtImportCheckpointCaptureOption <- function(
    captureCheckpoints
    , optionsFn = options
    , logInfo = logger::log_info
) {
  capture_enabled <- isTRUE(captureCheckpoints)
  optionsFn(multischolar.capture_test_checkpoints = capture_enabled)

  if (capture_enabled) {
    logInfo("Proteomics test checkpoint capture ENABLED")
  } else {
    logInfo("Proteomics test checkpoint capture DISABLED")
  }

  invisible(capture_enabled)
}

toggleProtImportMixedSpeciesInputs <- function(
    mixedSpeciesFasta
    , disableInput = shinyjs::disable
    , enableInput = shinyjs::enable
    , messageFn = message
) {
  if (isTRUE(mixedSpeciesFasta)) {
    disableInput("taxon_id")
    disableInput("organism_name")
    messageFn("[mod_prot_import] Mixed species FASTA enabled - organism inputs disabled")
    return(invisible(TRUE))
  }

  enableInput("taxon_id")
  enableInput("organism_name")
  messageFn("[mod_prot_import] Mixed species FASTA disabled - organism inputs enabled")

  invisible(FALSE)
}

resolveProtImportPrimaryUploadPath <- function(
    useShinyFiles
    , shinyPath = NULL
    , standardInput = NULL
) {
  if (isTRUE(useShinyFiles)) {
    return(shinyPath)
  }

  if (is.null(standardInput)) {
    return(NULL)
  }

  standardInput$datapath
}

resolveProtImportShinyFileVolumes <- function(
    volumes = NULL
    , getVolumes = shinyFiles::getVolumes
) {
  if (!is.null(volumes)) {
    return(volumes)
  }

  getVolumes()()
}

registerProtImportShinyFileChooser <- function(
    input
    , inputId
    , volumes
    , session
    , filetypes
    , chooseFile = shinyFiles::shinyFileChoose
) {
  # shinyFiles evaluates filetypes later, when its observer services a browser
  # request. Force the values here so callers registering several choosers in a
  # loop do not leave promises that all resolve to the final loop iteration.
  force(inputId)
  force(volumes)
  force(session)
  force(filetypes)

  chooseFile(
    input
    , inputId
    , roots = volumes
    , session = session
    , filetypes = filetypes
  )

  invisible(inputId)
}

handleProtImportShinyFileSelection <- function(
    selectedInput
    , volumes
    , localData
    , localField
    , output
    , outputId
    , parseFilePaths = shinyFiles::parseFilePaths
    , renderText = shiny::renderText
    , messageFn = message
    , catchErrors = FALSE
) {
  if (is.null(selectedInput) || is.integer(selectedInput)) {
    return(invisible(NULL))
  }

  bindSelection <- function() {
    file_info <- parseFilePaths(volumes, selectedInput)
    if (nrow(file_info) == 0) {
      return(invisible(NULL))
    }

    selected_path <- as.character(file_info$datapath[1])
    localData[[localField]] <- selected_path
    output[[outputId]] <- renderText(selected_path)

    invisible(selected_path)
  }

  if (!isTRUE(catchErrors)) {
    return(bindSelection())
  }

  tryCatch(
    bindSelection(),
    error = function(e) {
      messageFn(sprintf("   mod_prot_import_server ERROR in parseFilePaths: %s", e$message))
      invisible(NULL)
    }
  )
}

#' The organism every entry of a FASTA file names (KIT-345, P01/P03; VAL-835): the UniProt header's `OX=` taxon when all
#' entries carry the same one, with the `OS=` name when there is one. NULL when the file has no header with `OX=`, when
#' some entry has none, when the taxa differ, or when the file cannot be read.
#' @param fastaPath Path of the FASTA file.
#' @param readLinesFn Reader of the file's lines.
#' @return `list(taxon_id, organism_name)` or NULL.
#' @noRd
inferProtImportFastaOrganism <- function(fastaPath, readLinesFn = readLines) {
  if (!is.character(fastaPath) || length(fastaPath) != 1L || is.na(fastaPath) || !nzchar(fastaPath)) return(NULL)
  headers <- tryCatch(grep("^>", readLinesFn(fastaPath, warn = FALSE), value = TRUE), error = function(e) character())
  if (!length(headers)) return(NULL)
  has_ox <- grepl("[[:space:]]OX=[0-9]+", headers)
  if (!all(has_ox)) return(NULL)
  taxa <- unique(sub("^.*[[:space:]]OX=([0-9]+).*$", "\\1", headers))
  if (length(taxa) != 1L) return(NULL)
  has_os <- grepl("[[:space:]]OS=.+[[:space:]]OX=", headers)
  names_os <- unique(sub("^.*[[:space:]]OS=(.+?)[[:space:]]+OX=.*$", "\\1", headers[has_os], perl = TRUE))
  list(taxon_id = as.integer(taxa), organism_name = if (length(names_os)) names_os[[1L]] else paste("Taxon", taxa))
}

#' The organism an import uses (KIT-345, P01/P03; VAL-835). While the boxes still hold the Homo sapiens (9606) default, a FASTA
#' whose entries all carry one `OX=` taxon sets both; otherwise 9606 stays and `source` is "default", which the import summary
#' warns about. A value the user changed, or a mixed-species import (the organism is chosen afterwards), is kept.
#' @return `list(taxon_id, organism_name, source)`, source one of "user", "mixed", "fasta", "default".
#' @noRd
resolveProtImportOrganism <- function(taxonId, organismName, fastaPath, mixedSpecies = FALSE, inferFn = inferProtImportFastaOrganism) {
  if (isTRUE(mixedSpecies)) return(list(taxon_id = taxonId, organism_name = organismName, source = "mixed"))
  is_default <- isTRUE(as.numeric(taxonId) == 9606) && identical(organismName, "Homo sapiens")
  if (!is_default) return(list(taxon_id = taxonId, organism_name = organismName, source = "user"))
  inferred <- inferFn(fastaPath)
  if (!is.null(inferred)) return(list(taxon_id = inferred$taxon_id, organism_name = inferred$organism_name, source = "fasta"))
  list(taxon_id = taxonId, organism_name = organismName, source = "default")
}

#' The warning of the import summary while the organism is the unchecked Homo sapiens default (KIT-345; DRAFT).
#' @noRd
PROT_IMPORT_ORGANISM_DEFAULT_WARNING <- "Organism is set to Homo sapiens (9606): check it matches your data"
