# App probe (DIA with limpa): press "Compute RUV-III Covariates" (and its choice of no RUV) while the correlation filter runs.
test_that("limpa covariates pressed during a step", {
  skip_if_no_e2e_browser(); Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  lane <- read_e2e_manifest()[["prot_dia_limpa"]]
  root <- file.path(tempdir(), "ZZW-cov"); dir.create(root); id <- function(tab, x) e2e_input_id("proteomics", tab, x)
  d <- e2e_new_app_driver(case_id = "ZZWcov", launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(try(e2e_stop_driver(d)))
  e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L); e2e_select_omics(d, "proteomics", timeout = 60000L)
  e2e_complete_project_setup(d, "ZZWcov", root, timeout = 60000L); e2e_wait_for_selector(d, "prot-tab-setup", timeout = 60000L)
  p <- e2e_proteomics_project_paths(root, "ZZWcov"); guiEntryInstallUniprotCache(p)
  norm <- function(x) id("norm", x)
  # A press made even when the page has greyed the button, so the server's half is what answers.
  force_click <- function(x) d$get_js(sprintf(
    "var b=document.getElementById(%s); var was=b.disabled||b.classList.contains('disabled'); b.disabled=false; b.classList.remove('disabled'); b.click(); was",
    jsonlite::toJSON(norm(x), auto_unbox = TRUE)))
  notes <- function(tag) { text <- zzText(d, ".shiny-notification"); cat("\n-- ", tag, " --\n", text, "\n", sep = ""); text }
  during <- function(tag) {
    zzClear(d); Sys.sleep(1)
    # Press covariates when the page greys it, else 1.5 s after the filter press; keep a timeline of buttons and notices.
    d$get_js(sprintf(paste(
      "window.zz={line:[],notes:[],pressed:null,greyed:null}; var t0=Date.now(); var f=%s, c=%s; var last='', lastn='';",
      "var off=function(i){var b=document.getElementById(i); return !b ? 'absent' : (b.disabled || b.classList.contains('disabled'));};",
      "var timer=setInterval(function(){var t=Date.now()-t0; var s=off(f)+'/'+off(c)+'/'+document.documentElement.classList.contains('shiny-busy');",
      "if(s!==last){window.zz.line.push(t+':'+s); last=s;}",
      "var n=Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.replace(/\\s+/g,' ');}).join(' | ');",
      "if(n!==lastn){window.zz.notes.push(t+': '+n); lastn=n;}",
      "if(window.zz.pressed===null && (off(c)===true || t>1500)){var b=document.getElementById(c); window.zz.greyed=off(c); window.zz.pressed=t; b.disabled=false; b.classList.remove('disabled'); b.click();}",
      "if(t>60000) clearInterval(timer);},50); document.getElementById(f).click(); true"),
      jsonlite::toJSON(norm("apply_correlation_filter"), auto_unbox = TRUE), jsonlite::toJSON(norm("apply_ruv_covariates"), auto_unbox = TRUE)))
    Sys.sleep(75)
    cat("timeline", tag, "(ms: filter off/covariates off/busy):", d$get_js("window.zz.line.join(' ')"), "\n")
    cat("pressed at", d$get_js("window.zz.pressed"), "greyed then", d$get_js("String(window.zz.greyed)"), "\n")
    cat("notices over time", tag, ":", d$get_js("window.zz.notes.join(' || ')"), "\n")
    logs <- as.data.frame(d$get_logs())
    cat(utils::tail(grep("refused|worker|managed|RUV|orrelation", logs$message, value = TRUE), 40), sep = "\n")
    first <- notes(paste(tag, "right after the press"))
    e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = 600000L)
    Sys.sleep(40); e2e_wait_for_idle(d, timeout = 240000L)
    last <- notes(paste(tag, "40 s after the filter"))
    e2e_wait_for_r6_state(d, "proteomics", "correlation_filtered", timeout = 10000L)
    cat("summary", tag, ":", zzText(d, paste0("#", norm("ruv_covariates_summary"))), "\n")
    expect_match(d$get_js("window.zz.notes.join(' ')"), "is still running, so nothing was done", fixed = TRUE)
    expect_false(grepl("A step is still running", paste(first, last), fixed = TRUE))
    expect_false(grepl("RUV-III (covariates )?(applied|skipped)", last))
  }
  e2e_with_failure_artifacts(d, "ZZWcov", {
    e2e_upload_lane_inputs(d, lane)
    e2e_set_input_and_idle(d, id("import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(d, "proteomics"); e2e_wait_for_step_status(d, "proteomics", "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(d, lane, timeout = 180000L); e2e_wait_for_step_status(d, "proteomics", "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_limpa_qc(d, timeout = 240000L)
    e2e_switch_workflow_tab(d, "proteomics", "normalization"); e2e_wait_for_selector(d, "prot-tab-normalization", timeout = 60000L); Sys.sleep(3)
    for (v in list(list("ruv_design", "groups_all_features"), list("ruv_k_rule", "user"), list("ruv_k_user", 1))) try(e2e_set_input_and_idle(d, norm(v[[1]]), v[[2]], timeout = 60000L))
    zzClear(d); e2e_click_testid(d, "prot-norm-run", timeout = 240000L)
    zzWaitNote(d, "stage ready|Error", 600, "the normalisation"); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 240000L)
    e2e_set_input_and_idle(d, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 60000L)
    e2e_set_input_and_idle(d, norm("min_pearson_correlation_threshold"), 0.4, timeout = 60000L)
    during("covariates")
    # The same button, pressed again once the filter has finished, computes the covariates.
    zzClear(d); e2e_click_input_id(d, norm("apply_ruv_covariates"), timeout = 240000L)
    e2e_wait_for_r6_state(d, "proteomics", "ruv_covariates", timeout = 600000L); Sys.sleep(20); e2e_wait_for_idle(d, timeout = 240000L)
    notes("covariates after")
    # The choice of no RUV on the same button.
    e2e_set_input_and_idle(d, norm("ruv_design"), "none", timeout = 60000L)
    during("no RUV")
    zzClear(d); e2e_click_input_id(d, norm("apply_ruv_covariates"), timeout = 240000L); Sys.sleep(10); e2e_wait_for_idle(d, timeout = 240000L)
    expect_match(notes("no RUV after"), "skipped", fixed = TRUE)
  })
})
