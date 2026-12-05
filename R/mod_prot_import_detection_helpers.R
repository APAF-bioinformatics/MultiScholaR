resolveProtImportDetectionFilename <- function(
    useShinyFiles
    , filePath
    , searchResultsStandard = NULL
    , basenameFn = basename
) {
  if (isTRUE(useShinyFiles)) {
    return(basenameFn(filePath))
  }

  if (is.null(searchResultsStandard) || is.null(searchResultsStandard$name)) {
    return(NULL)
  }

  searchResultsStandard$name
}

applyProtImportDetectedFormat <- function(
    localData
    , formatInfo
    , logInfo = logger::log_info
) {
  localData$detected_format <- formatInfo$format
  localData$format_confidence <- formatInfo$confidence

  logInfo(sprintf("Detected format: %s (confidence: %s)", formatInfo$format, formatInfo$confidence))

  invisible(formatInfo)
}

resetProtImportFormatDetectionState <- function(
    localData
    , errorMessage
    , logError = logger::log_error
) {
  logError(paste("Error detecting file format:", errorMessage))
  localData$detected_format <- "unknown"
  localData$format_confidence <- 0

  invisible(list(
    format = "unknown"
    , confidence = 0
    , errorMessage = errorMessage
  ))
}

runProtImportFormatDetection <- function(
    filePath
    , useShinyFiles
    , localData
    , searchResultsStandard = NULL
    , readHeaders = readProtImportHeaders
    , resolveFilename = resolveProtImportDetectionFilename
    , detectFormat = detectProteomicsFormat
    , applyDetectedFormat = applyProtImportDetectedFormat
    , resetDetectionState = resetProtImportFormatDetectionState
    , logInfo = logger::log_info
    , logError = logger::log_error
    , detectPsm = detectProtImportPsmFile
) {
  tryCatch({
    headers <- readHeaders(filePath)
    filename <- resolveFilename(
      useShinyFiles = useShinyFiles
      , filePath = filePath
      , searchResultsStandard = searchResultsStandard
    )

    format_info <- detectFormat(
      headers = headers
      , filename = filename
    )

    detected <- applyDetectedFormat(
      localData = localData
      , formatInfo = format_info
      , logInfo = logInfo
    )

    # KIT-302 (VAL-593): a Proteome Discoverer PSM export is told by its columns, whatever the scorer says (a quoted
    # header is not scored as pd_tmt); the box then asks for the user's confirmation. Any other file: state as before.
    psm_info <- detectPsm(filePath)
    if (!is.null(psm_info)) {
      localData$detected_format <- "pd_tmt"
      localData$format_confidence <- 1
      localData$psm_info <- psm_info
      localData$psm_rollup <- NULL
      logInfo("Detected a Proteome Discoverer PSM export (peptide-spectrum matches).")
    } else if (!is.null(shiny::isolate(localData$psm_info))) {
      localData$psm_info <- NULL
    }
    detected
  }, error = function(e) {
    resetDetectionState(
      localData = localData
      , errorMessage = e$message
      , logError = logError
    )
  })
}

resolveActiveProtImportFormat <- function(formatOverride, detectedFormat) {
  if (identical(formatOverride, "auto")) {
    return(detectedFormat)
  }

  formatOverride
}
