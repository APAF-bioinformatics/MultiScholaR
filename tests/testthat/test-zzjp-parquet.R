options(chromote.timeout = 90)
library(testthat)
# Audit probe (not for merge): a parquet DIA-NN report imported; what the page and the log say, second by second.
source(testthat::test_path("zzj-body.R"), local = TRUE)
.uxg_parquet <- function(lane) {
  table <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, quote = "")
  single <- function(x) readBin(writeBin(as.double(x), raw(), size = 4), "double", length(x), size = 4)
  for (name in names(table)[vapply(table, is.double, logical(1))]) {
    value <- table[[name]]
    if (grepl("Q.Value", name, fixed = TRUE)) {
      value <- value / 100
      value[1:2] <- c(1.66533e-16, 3.45e-23)
    }
    table[[name]] <- single(value)
  }
  path <- file.path(tempdir(), "report.parquet")
  arrow::write_parquet(table, path)
  path
}


test_that("ZZJ parquet import", {
  skip_if_no_e2e_browser(); skip_if_not_installed("arrow"); a <- zzj("dia", environment()); on.exit(a$stop(), add = TRUE)
  for (how in c("override", "plain")) { root <- file.path(tempdir(), paste0("ZZPQ", how)); d <- a$start(root, "ZZPQ"); id <- function(x) e2e_input_id("proteomics", "import", x); path <- .uxg_parquet(read_e2e_manifest()[["prot_dia"]])
    e2e_upload_file(d, id("search_results_standard"), path); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L)
    if (how == "override") { e2e_set_input(d, id("format_override"), read_e2e_manifest()[["prot_dia"]]$import_tool); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 120000L) }
    fasta <- tryCatch({ up <- e2e_upload_lane_inputs; environment(up) <- list2env(list(e2e_lane_seed_path = function(...) path), parent = environment(up)); if (how == "plain") up(d, read_e2e_manifest()[["prot_dia"]]); TRUE }, error = function(e) conditionMessage(e)); cat("\n#### PARQUET", how, "#### other uploads:", fasta, "\n")
    zzjWatch(d); r <- tryCatch({ e2e_click_process_import(d, "proteomics"); "pressed" }, error = function(e) conditionMessage(e)); t0 <- Sys.time(); cat("press:", r, "\n")
    for (k in 1:16) { Sys.sleep(15); s <- a$step(d)[[1]]; cat("  ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s: setup_import", s, "| shown:", substr(gsub("\\s+", " ", zzText(d, ".shiny-notification,.modal-dialog")), 1, 400), "| button:", as.character(d$get_js(sprintf("var e=document.getElementById('%s'); e ? e.innerText + '|disabled ' + e.disabled + '|' + e.className : 'none'", id("process_data")))), "\n"); if (identical(s, "complete")) break; if (k == 6) try(e2e_click_process_import(d, "proteomics")) }
    cat("said:", substr(zzjSeen(d), 1, 1500), "\n-- app log --", substr(utils::tail(as.character(unlist(d$get_logs()$message)), 60), 1, 300), sep = "\n"); a$stop() }
  expect_true(TRUE)
})
