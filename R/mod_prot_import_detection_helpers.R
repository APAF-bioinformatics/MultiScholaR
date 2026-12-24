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
  localData$detection_error <- NULL
  localData$format_missing <- NULL
  localData$format_problem <- NULL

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
  localData$detection_error <- errorMessage
  localData$format_missing <- NULL
  localData$format_problem <- NULL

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
  # KIT-302 (VAL-593): a Proteome Discoverer PSM export is told by its columns, whatever the format scorer says (a quoted
  # header is not scored as pd_tmt, and a zip of .txt members has no header the scorer can read), so the check runs on its
  # own, before the scorer. The box then asks for the user's confirmation. Any other file: state as before, and a stale
  # PSM state is cleared.
  psm_info <- tryCatch(detectPsm(filePath), error = function(e) NULL)
  if (!is.null(psm_info)) {
    localData$detected_format <- "pd_tmt"
    localData$format_confidence <- 1
    localData$psm_info <- psm_info
    localData$psm_rollup <- NULL
    localData$format_missing <- NULL
    localData$format_problem <- protImportRefusalReason(filePath, "pd_tmt")
    logInfo("Detected a Proteome Discoverer PSM export (peptide-spectrum matches).")
    return(invisible(list(format = "pd_tmt", confidence = 1)))
  }
  if (!is.null(shiny::isolate(localData$psm_info))) {
    localData$psm_info <- NULL
    localData$psm_rollup <- NULL
  }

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

    applied <- applyDetectedFormat(
      localData = localData
      , formatInfo = format_info
      , logInfo = logInfo
    )
    localData$format_missing <- protImportMissingColumns(headers, format_info$format)
    localData$format_problem <- protImportRefusalReason(filePath, format_info$format, headers)
    applied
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
