library(testthat)
for (e in parse(testthat::test_path("test-e2e-audit-li-psm.R"), keep.source = FALSE)) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
body_text <- function(d) gsub("[[:space:]]+", " ", d$get_js("document.body.innerText"))
standing <- function(d) paste(unlist(d$get_js("Array.from(document.querySelectorAll('.shiny-notification-content-text')).map(function(e){return e.innerText;})")), collapse = " | ")
import_folder <- function(d, omic, folder) {
  e2e_switch_workflow_tab(d, omic, if (omic == "proteomics") "design_matrix" else "design", timeout = 180000L)
  e2e_click_input_id(d, e2e_input_id(omic, "design", "show_import_modal"), timeout = 120000L)
  box <- e2e_input_id(omic, "design", if (omic == "proteomics") "import_dir_text" else "import_dir")
  e2e_wait_for_input_id(d, box, timeout = 120000L)
  e2e_set_input_and_idle(d, box, folder, timeout = 60000L)
  e2e_click_input_id(d, e2e_input_id(omic, "design", "confirm_import"), timeout = 120000L)
}
lanes <- c(metabolomics = "metab_lc", lipidomics = "lipid_canonical", proteomics = "prot_dia")
for (omic in names(lanes)) local({
  omic <- omic
  test_that(paste("C Na as replicate number", omic), {
    app(paste0("AUD-C-", omic), omic, function(d, root) {
      lane <- read_e2e_manifest()[[lanes[[omic]]]]
      e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic)
      e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
      design <- e2e_read_lane_design(lane)
      for (word in c("Na", "NA")) {
        folder <- file.path(root, paste0("given", if (word == "Na") 1 else 2)); dir.create(folder)
        utils::write.table(data.frame(Run = design$sample, group = design$group, replicates = word), file.path(folder, "design_matrix.tab"),
          sep = "\t", row.names = FALSE, quote = FALSE)
        d$get_js("window.__seen=[]; true")
        import_folder(d, omic, folder)
        rd(function() seen(d), function(x) grepl("no replicate number", x), 60); Sys.sleep(3)
        said <- seen(d); page <- body_text(d); at <- regexpr("no replicate number", page)
        say("C", omic, word, "| seen", said, "| page", if (at > 0) substr(page, max(1, at - 200), at + 300) else "not on the page")
        expect_match(said, "no replicate number")
        expect_true(all(vapply(design$sample[1:2], function(r) grepl(r, said, ignore.case = TRUE), NA)))
        if (word == "Na") expect_match(said, "The value \"Na\"", fixed = TRUE)
      }
    })
  })
})

test_that("D a FASTA notice after the FASTA was corrected and imported again", {
  app("AUD-D", "proteomics", function(d, root) {
    lane <- read_e2e_manifest()[["prot_dia"]]
    bad <- file.path(root, "bad.fasta"); writeLines(c("hello", "world"), bad)
    one <- lane; one$fasta_file <- NULL
    e2e_upload_lane_inputs(d, one); e2e_upload_file(d, pid("fasta_file_standard"), bad)
    e2e_wait_for_idle(d, timeout = 120000L); e2e_click_process_import(d, "proteomics")
    rd(function() seen(d), function(x) grepl("FASTA file could not be read", x), 120)
    e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 180000L)
    say("D after the bad file:", standing(d))
    Sys.sleep(12)
    e2e_upload_lane_inputs(d, lane); e2e_wait_for_idle(d, timeout = 120000L)
    d$get_js("window.__seen=[]; true")
    e2e_click_process_import(d, "proteomics"); e2e_answer_start_again(d)
    rd(function() seen(d), function(x) grepl("Data import successful", x), 180); Sys.sleep(5)
    say("D after the corrected file: seen", seen(d), "| STANDING", standing(d))
    expect_no_match(standing(d), "FASTA file could not be read")
  })
})

test_that("E the other folder's notice after other data are imported", {
  skip_if_no_e2e_browser()
  given <- new.env()
  app("AUD-E1", "metabolomics", function(d, root) {
    lane <- read_e2e_manifest()[["metab_lc"]]
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "metabolomics")
    e2e_wait_for_step_status(d, "metabolomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_metab_design_from_manifest(d, lane, timeout = 180000L)
    e2e_wait_for_step_status(d, "metabolomics", "design_matrix", "complete", timeout = 180000L)
    given$folder <- file.path(e2e_project_base_dir(root, "aud"), "scripts", "metabolomics")
    # its own folder: the notice must not come
    d$get_js("window.__seen=[]; true"); import_folder(d, "metabolomics", given$folder)
    e2e_answer_start_again(d); Sys.sleep(10); say("E own folder: seen", seen(d))
    expect_no_match(seen(d), "not this project's own folder")
  })
  app("AUD-E2", "metabolomics", function(d, root) {
    lane <- read_e2e_manifest()[["metab_lc"]]
    import_folder(d, "metabolomics", given$folder)
    rd(function() seen(d), function(x) grepl("not this project's own folder", x), 120); say("E other folder:", standing(d))
    expect_match(seen(d), "not this project's own folder")
    Sys.sleep(15)
    e2e_switch_workflow_tab(d, "metabolomics", "import", timeout = 180000L)
    e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, "metabolomics"); e2e_answer_start_again(d)
    Sys.sleep(10); say("E after other data: STANDING", standing(d))
    expect_no_match(standing(d), "not this project's own folder")
  })
})
