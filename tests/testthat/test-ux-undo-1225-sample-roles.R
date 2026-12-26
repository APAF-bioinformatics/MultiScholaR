# The record of removed blank and empty samples belongs to one data file: a new file starts without it, and
# config.ini does not bring it back.

test_that("a new data file starts without the removed samples an earlier design recorded in config.ini", {
    stored <- NULL
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    loadProtImportConfigurationResources(workflowData = list(), experimentPaths = list(source_dir = tempdir()),
        useShinyFiles = FALSE, configFilePath = NULL, configFileStandard = NULL, uniprotMappingFile = NULL,
        uniprotMappingStandard = NULL, uniparcMappingFile = NULL, uniparcMappingStandard = NULL,
        updateStatus = function(...) NULL, messageFn = function(...) NULL,
        resolveUploadPath = function(...) NULL,
        loadConfiguration = function(...) list(sampleRoles = list(removed_blank = "blank_1"), section = list(a = "1")),
        storeConfiguration = function(workflowData, configList, ...) stored <<- configList,
        loadOptionalMappings = function(...) NULL)
    expect_identical(stored, list(section = list(a = "1")))
})

test_that("saving config.ini does not take back the removed samples of the file, and keeps its other sections", {
    path <- withr::local_tempfile(fileext = ".ini")
    ini::write.ini(list(sampleRoles = list(removed_blank = "blank_1", removed_empty = "empty_1"),
        other = list(kept = "yes")), path)
    writeOmicConfigIni(list(section = list(a = "1")), path)
    saved <- ini::read.ini(path)
    expect_null(saved$sampleRoles)
    expect_identical(saved$other$kept, "yes")
    writeOmicConfigIni(list(sampleRoles = list(removed_blank = "blank_2")), path)
    expect_identical(ini::read.ini(path)$sampleRoles, list(removed_blank = "blank_2"))
})
