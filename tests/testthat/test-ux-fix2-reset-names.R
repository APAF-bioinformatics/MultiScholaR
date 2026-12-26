# The Design page's Reset in the running modules: a choice with nothing to reset, with something to reset, and pressed
# twice, never ends the session; an error inside a reset or a rename leaves the design as it was.

uxrScopes <- c("sample_names", "removed_samples", "factors", "contrasts", "formula", "last_save", "all")

uxrLane <- function(lane_id, actions) {
  kit247Lane(lane_id, "import", function(api, probe) {
    tab <- if (identical(probe$lane$omic_type, "proteomics")) "design_matrix-" else "design-"
    b <- function(name) paste0(tab, "builder-", name)
    a <- list(probe = probe,
      set = function(...) {
        v <- list(...)
        names(v) <- b(names(v))
        api$set(v)
      },
      runs = function() sort(setdiff(api$choices(b("selected_runs")), "")),
      click = function(name) {
        kit247Click(api, b(name))
        probe$flush()
      },
      reset = function(scope) {
        probe$clear_notes()
        api$set(stats::setNames(list(scope), b("reset_scope")))
        kit247Click(api, b("reset_changes"))
        kit247Click(api, b("confirm_reset"))
        probe$flush()
        probe$notes()
      },
      save = function() {
        kit247Click(api, b("save_results"))
        probe$flush()
        list(design = as.data.frame(probe$bus("design_matrix")),
          contrasts = as.character(probe$bus("contrasts_tbl")$contrasts))
      })
    api$set(stats::setNames(list("design"), api$tabs))
    a$imported <- a$runs()
    design <- guiEntryReadDesign(api)
    design$sample <- e2e_match_available_values(design$sample, a$imported)
    a$groups <- split(design$sample, design$group)
    a$assign <- function() {
      for (name in names(a$groups)) {
        a$set(new_factor = name)
        a$click("add_factor")
      }
      for (name in names(a$groups)) {
        a$set(selected_runs = a$groups[[name]], factor1_select = name, factor2_select = "", factor3_select = "",
          replicate_start = 1L)
        a$click("assign_metadata")
      }
      a$set(contrast_group1 = names(a$groups)[[1L]], contrast_group2 = names(a$groups)[[2L]])
      a$click("add_contrast")
      a$set(formula_string = "~ 0 + group")
    }
    actions(a)
  })
}

uxrLanes <- c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc", "trx_screen")

test_that("Sample names only, with no sample renamed, says so and leaves the design by value", {
  for (lane_id in uxrLanes) {
    uxrLane(lane_id, function(a) {
      a$assign()
      saved <- a$save()
      expect_gt(nrow(saved$design), 0L)
      for (press in 1:2) {
        notes <- a$reset("sample_names")
        expect_true(any(grepl("Nothing was reset: no sample has been renamed", notes, fixed = TRUE)), info = lane_id)
      }
      expect_identical(a$runs(), a$imported, info = lane_id)
      expect_identical(a$save(), saved, info = lane_id)
    })
  }
})

test_that("every Reset choice, with nothing and with something to reset, twice, leaves the page working", {
  for (lane_id in uxrLanes) {
    uxrLane(lane_id, function(a) {
      for (scope in uxrScopes) for (press in 1:2) a$reset(scope)
      expect_identical(a$runs(), a$imported, info = lane_id)
      for (scope in uxrScopes) {
        a$assign()
        a$set(sample_to_rename = a$runs()[[1L]], new_sample_name = "uxr_renamed")
        a$click("rename_sample")
        expect_true("uxr_renamed" %in% a$runs(), info = paste(lane_id, scope))
        # a sample that was not renamed
        dropped <- setdiff(a$runs(), "uxr_renamed")[[1L]]
        a$set(samples_to_remove = dropped)
        a$click("remove_samples")
        for (press in 1:2) a$reset(scope)
        # the names alone: the removed sample stays removed
        if (scope == "sample_names") expect_identical(a$runs(), setdiff(a$imported, dropped), info = paste(lane_id, scope))
        if (scope == "all") expect_identical(a$runs(), a$imported, info = paste(lane_id, scope))
        a$reset("all")
        expect_identical(a$runs(), a$imported, info = paste(lane_id, scope))
      }
    })
  }
})

test_that("an error inside a reset or a rename leaves the design as it was and the page working", {
  for (lane_id in c("prot_lfq", "lipid_canonical")) {
    uxrLane(lane_id, function(a) {
      a$assign()
      a$set(sample_to_rename = a$runs()[[1L]], new_sample_name = "uxr_renamed")
      a$click("rename_sample")
      renamed <- a$runs()
      saved <- a$save()
      testthat::with_mocked_bindings({
        notes <- a$reset("sample_names")
        expect_true(any(grepl("The reset did not finish", notes, fixed = TRUE)), info = lane_id)
      }, omicsDesignRenameAll = function(...) stop("boom"))
      expect_identical(a$runs(), renamed, info = lane_id)
      expect_identical(a$save(), saved, info = lane_id)
      # fails after the design and the tables were changed: both are put back
      testthat::with_mocked_bindings({
        a$probe$clear_notes()
        a$set(sample_to_rename = renamed[[2L]], new_sample_name = "uxr_second")
        a$click("rename_sample")
        expect_true(any(grepl("The rename did not finish", a$probe$notes(), fixed = TRUE)), info = lane_id)
      }, omicsDesignComposeRenames = function(...) stop("boom"))
      expect_identical(a$runs(), renamed, info = lane_id)
      expect_identical(a$save(), saved, info = lane_id)
    })
  }
})
