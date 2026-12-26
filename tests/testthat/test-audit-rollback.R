library(testthat)
# Audit tooling, never merged: an error raised right after the k-th change of a reset or rename; everything the builder holds, before and after.
.rb <- function(lane_id) {
  arm <- new.env(); arm$k <- 0L; arm$n <- 0L; arm$formula <- character(); got <- new.env()
  flds <- c("design_matrix", "data_cln", "sample_names", "groups", "factors", "contrasts", "removed_samples", "renames", "snapshots", "reset_all_tick")
  wrap <- function(state) { for (f in intersect(flds, names(state))) local({ real <- state[[f]]; me <- f; w <- function(value) { if (missing(value)) return(real()); real(value); arm$n <- arm$n + 1L; if (arm$k > 0L && arm$n == arm$k) stop(paste("boom after", me)) }; attr(w, "dia_reference") <- attr(real, "dia_reference", exact = TRUE); state[[me]] <<- w }); state }
  real_edits <- registerOmicsDesignEdits; real_reset <- resetOmicsDesignBuilder
  with_mocked_bindings({
    kit247Lane(lane_id, "import", function(api, probe) {
      prot <- identical(probe$lane$omic_type, "proteomics"); tab <- if (prot) "design_matrix-" else "design-"; b <- function(x) paste0(tab, "builder-", x)
      set <- function(...) { v <- list(...); names(v) <- b(names(v)); api$set(v) }; click <- function(x) { kit247Click(api, b(x)); probe$flush() }; runs <- function() sort(setdiff(api$choices(b("selected_runs")), ""))
      state <- got$state; adapter <- got$adapter
      snap <- function() shiny::isolate(adapter$scope(function() { v <- lapply(stats::setNames(setdiff(flds, "data_cln"), setdiff(flds, "data_cln")), function(f) if (is.function(state[[f]])) state[[f]]())
        d <- adapter$read_data(state$data_cln); if (prot) { d <- resolveDIAOwnedValue(d, probe$manager()); v$data <- sort(unique(as.character(d$Run))); v$cells <- digest::digest(as.data.frame(d)) } else { v$data <- lapply(d, names); v$cells <- digest::digest(lapply(d, as.data.frame)) }
        v$kept <- sort(state$kept_ordinary$runs); v$formula <- api$input(b("formula_string")); v }))
      agree <- function(s) { r <- as.character(s$design_matrix$Run); if (prot) setequal(r, s$data) else all(r %in% unlist(s$data)) }
      design <- guiEntryReadDesign(api); design$sample <- e2e_match_available_values(design$sample, runs()); g <- split(design$sample, design$group)
      build <- function() { for (n in names(g)) { set(new_factor = n); click("add_factor") }; for (n in names(g)) { set(selected_runs = g[[n]], factor1_select = n, factor2_select = "", factor3_select = "", replicate_start = 1L); click("assign_metadata") }
        set(contrast_group1 = names(g)[[1L]], contrast_group2 = names(g)[[2L]]); click("add_contrast"); set(formula_string = "~ 0 + group"); click("save_results"); all <- runs(); set(sample_to_rename = all[[1L]], new_sample_name = "rb_new"); click("rename_sample"); set(samples_to_remove = all[[2L]]); click("remove_samples")
        set(sample_role_runs = all[[3L]], sample_role_type = "qc"); click("set_sample_role"); set(sample_role_runs = all[[4L]], sample_role_type = "sample"); click("set_sample_role"); state$kept_ordinary$runs <- union(state$kept_ordinary$runs, all[[1L]]); if (!identical(probe$lane$omic_type, "transcriptomics")) set(formula_string = "~ 0 + group + replicates") }
      build(); s0 <- snap(); cat("RBK", lane_id, "built | runs:", s0$design_matrix$Run, "| data agrees:", agree(s0), "| kept:", s0$kept, "\n", file = stderr())
      check <- function(what, before) { after <- snap(); diff <- names(before)[!vapply(names(before), function(n) identical(before[[n]], after[[n]]), NA)]; said <- paste(probe$notes(), collapse = " | "); fired <- arm$k > 0L && arm$n >= arm$k
        cat("RBK", lane_id, if (!fired) "no fault" else if (length(diff)) "FAIL" else "PASS", what, "after change", arm$k, "| differs:", if (length(diff)) diff else "nothing", "| design and data agree:", agree(after), "| said:", substr(said, 1, 220), "\n", file = stderr())
        if (fired && length(diff)) for (n in intersect(diff, c("kept", "formula", "data"))) cat("RBK   ", n, ":", unlist(before[[n]]), "->", unlist(after[[n]]), "\n", file = stderr()); fired }
      for (sc in c("sample_names", "removed_samples", "factors", "contrasts", "formula", "last_save", "all")) for (k in 1:20) { before <- snap(); probe$clear_notes(); set(reset_scope = sc); kit247Click(api, b("reset_changes")); arm$k <- k; arm$n <- 0L; arm$reset <- TRUE; kit247Click(api, b("confirm_reset")); probe$flush(); fired <- check(paste("reset", sc), before); arm$k <- 0L; arm$reset <- FALSE
        if (!fired) { set(reset_scope = "all"); kit247Click(api, b("reset_changes")); kit247Click(api, b("confirm_reset")); probe$flush(); build(); break } }
      for (way in c("rename", "bulk")) for (k in 1:8) { before <- snap(); probe$clear_notes(); arm$k <- k; arm$n <- 0L; r <- setdiff(runs(), ""); if (way == "rename") { set(sample_to_rename = "rb_new", new_sample_name = "rb_two"); click("rename_sample") } else { set(samples_to_transform = r[[length(r)]], transform_mode = "before_underscore"); click("bulk_rename") }; fired <- check(way, before); arm$k <- 0L; if (!fired) break }
      cat("RBK", lane_id, "COMPLETE\n", file = stderr()) })
  }, registerOmicsDesignEdits = function(input, session, state, adapter) { got$state <- state; got$adapter <- adapter; real_edits(input, session, wrap(state), adapter) },
     resetOmicsDesignBuilder = function(scope, imported, saved, state, adapter, updateFormula) real_reset(scope, imported, saved, if (isTRUE(arm$reset)) wrap(state) else state, adapter, updateFormula), .package = "MultiScholaR")
  expect_true(TRUE)
}
for (id in c("prot_lfq", "prot_dia")) test_that(paste("RBK", id), .rb(id))
