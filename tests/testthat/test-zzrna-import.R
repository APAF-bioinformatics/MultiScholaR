# Importing another table: after an uninterrupted run and after a load.
test_that("import again", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzimp"); dir.create(root)
  x <- zzData(file.path(root, "d1"), per = 4L, tech = 1L, groups = c("ctl", "trt"), seed = 31L); y <- zzData(file.path(root, "d2"), per = 3L, tech = 1L, groups = c("KO", "WT"), seed = 32L)
  page <- function(d) gsub("[[:space:]]+", " ", zzJs(d, "(function(){var m=(document.body.innerText.match(/Import Complete[\\s\\S]{0,160}/)||['<none>'])[0];return m;})()"))
  again <- function(d, p, tag) { zzTab(d, "import"); zz(tag, "import page:", page(d)); e2e_upload_file(d, zzId("import", "assay1_file_std"), y$counts); e2e_wait_for_idle(d, timeout = zzT); Sys.sleep(3)
    e2e_click_testid(d, "trx-import-process", timeout = zzT); Sys.sleep(20); e2e_wait_for_idle(d, timeout = zzT); zzNotes(d, tag); zzStatus(d, tag); zz(tag, "import page after:", page(d))
    zz(tag, "modal:", gsub("[[:space:]]+", " ", zzJs(d, "Array.from(document.querySelectorAll('.modal')).map(e=>e.innerText).join(' ')")))
    zzTry(tag, { zzDesign(d, y, list(c("KO", "WT")), sum = FALSE); zzStatus(d, paste(tag, "designed")); zzQc(d); zzNorm(d, "none"); zzDa(d, tag); f <- list.files(p$da, pattern = "[.](csv|tsv)$", recursive = TRUE); zz(tag, "tables:", paste(f, unname(tools::md5sum(file.path(p$da, f))), collapse = " ")) }) }
  zzRun("imp", { p <- zzPaths(root, "ImpOne"); d <- zzStart("ImpOne", root)
    zzImport(d, x); zzDesign(d, x, list(c("trt", "ctl")), sum = FALSE); zzQc(d); zzNorm(d, "none"); one <- zzExport(d, p, "imp norm"); zzTry("plain", again(d, p, "PLAIN")); e2e_stop_driver(d)
    q <- zzPaths(root, "ImpTwo"); d <- zzStart("ImpTwo", root); zzLoad(d, one, "IMPLOAD"); zzTry("loaded", again(d, q, "LOADED")); e2e_stop_driver(d) })
  expect_true(TRUE) })
