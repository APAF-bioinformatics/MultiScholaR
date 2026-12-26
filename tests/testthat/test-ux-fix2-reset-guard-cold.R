# The Reset and rename guard holds the proteomics long table by its saved reference: it reads no table of its own, and
# an error after the table was replaced puts the old one back, on the page and on disk.

uxrgLane <- function(lane_id, actions) {
  kit247Lane(lane_id, "import", function(api, probe) {
    prot <- identical(probe$lane$omic_type, "proteomics")
    tab <- if (prot) "design_matrix-" else "design-"
    b <- function(name) paste0(tab, "builder-", name)
    held <- new.env(parent = emptyenv())
    a <- list(probe = probe, prot = prot, held = held,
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
      rename = function(from, to) {
        probe$clear_notes()
        api$set(stats::setNames(list(from, to), b(c("sample_to_rename", "new_sample_name"))))
        kit247Click(api, b("rename_sample"))
        probe$flush()
        probe$notes()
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
      },
      formula = function() api$input(b("formula_string")),
      # The builder's table: as held (a reference in proteomics), read for the page, and as the saved head records it.
      table = function() {
        state <- held$state
        manager <- probe$manager()
        withDIAStateScope(manager, function() shiny::isolate({
          list(held = getDIAReactiveReference(state$data_cln), shown = state$data_cln(),
            head = manager$.context$snapshot$design_current,
            disk = if (prot) materializeDIATable(manager$.context, manager$.context$snapshot$design_current))
        }))
      })
    api$set(stats::setNames(list("design"), api$tabs))
    design <- guiEntryReadDesign(api)
    design$sample <- e2e_match_available_values(design$sample, a$runs())
    groups <- split(design$sample, design$group)
    for (name in names(groups)) {
      a$set(new_factor = name)
      a$click("add_factor")
    }
    for (name in names(groups)) {
      a$set(selected_runs = groups[[name]], factor1_select = name, factor2_select = "", factor3_select = "",
        replicate_start = 1L)
      a$click("assign_metadata")
    }
    a$set(contrast_group1 = names(groups)[[1L]], contrast_group2 = names(groups)[[2L]], formula_string = "~ 0 + group")
    a$click("add_contrast")
    actions(a)
  })
}

# Runs `code` with the guard's state kept, and, when `fail` is TRUE, with an error after the whole edit.
uxrgGuard <- function(a, code, fail = FALSE) {
  guard <- get("runOmicsDesignGuardedEdit", asNamespace("MultiScholaR"))
  testthat::local_mocked_bindings(runOmicsDesignGuardedEdit = function(state, adapter, action, operation, ...) {
    a$held$state <- state
    guard(state, adapter, action, ..., operation = if (fail) function() {
      operation()
      a$held$failed_with <- withDIAStateScope(a$probe$manager(),
        function() shiny::isolate(getDIAReactiveReference(state$data_cln)))
      stop("boom")
    } else operation)
  }, .package = "MultiScholaR")
  force(code)
}

test_that("a reset or a rename that succeeds reads no long table for the guard", {
  for (lane_id in c("prot_lfq", "prot_dia")) {
    uxrgLane(lane_id, function(a) {
      reads <- new.env(parent = emptyenv())
      original <- get("materializeDIATable", asNamespace("MultiScholaR"))
      testthat::local_mocked_bindings(materializeDIATable = function(...) {
        reads$count <- reads$count + 1L
        original(...)
      }, .package = "MultiScholaR")
      run <- function(steps) {
        reads$count <- 0L
        steps()
        reads$count
      }
      first <- a$runs()[[1L]]
      steps <- function() {
        a$rename(first, "uxr_renamed")
        a$reset("sample_names")
        a$rename(first, "uxr_renamed")
        a$reset("all")
      }
      guarded <- run(steps)
      testthat::local_mocked_bindings(runOmicsDesignGuardedEdit = function(state, adapter, action, operation, ...) operation(),
        .package = "MultiScholaR")
      bare <- run(steps)
      message(sprintf("uxrg full table reads, %s: with the guard %d, without it %d", lane_id, guarded, bare))
      expect_identical(guarded, bare, info = lane_id)
    })
  }
})

test_that("an error after the table was replaced puts the old table back, on the page and on disk", {
  for (lane_id in c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc", "trx_screen")) {
    uxrgLane(lane_id, function(a) {
      first <- a$runs()[[1L]]
      uxrgGuard(a, a$rename(first, "uxr_renamed"))
      renamed <- a$runs()
      expect_true("uxr_renamed" %in% renamed, info = lane_id)
      saved <- a$save()
      before <- a$table()
      for (edit in c("rename", "sample_names", "all")) {
        info <- paste(lane_id, edit)
        notes <- uxrgGuard(a, if (edit == "rename") a$rename(renamed[[2L]], "uxr_second") else a$reset(edit), fail = TRUE)
        expect_true(any(grepl("did not finish", notes, fixed = TRUE)), info = info)
        # the edit had replaced the table before the error
        expect_false(identical(a$held$failed_with, before$held), info = info)
        expect_identical(a$table(), before, info = info)
        expect_identical(a$runs(), renamed, info = info)
        expect_identical(a$save(), saved, info = info)
      }
      # after the put-backs: a rename, a save, and the saved tables read back by a second owner of the same store
      a$rename(renamed[[2L]], "uxr_second")
      expect_true(all(c("uxr_renamed", "uxr_second") %in% a$runs()), info = lane_id)
      again <- a$save()
      expect_true(all(c("uxr_renamed", "uxr_second") %in% again$design$Run), info = lane_id)
      store <- a$probe$manager()$.context$store
      reopened <- newDIAStateAdapter(newWorkflowEntityStore(dirname(store$directory), store$identity$project_id,
        store$identity$workflow_id, max_cache_bytes = 0), reopen = TRUE)
      reopened$.context$reference_states <- TRUE
      withDIAStateScope(reopened, function() {
        design <- readWorkflowHeadDesignForKeyCheck(reopened)$design
        expect_setequal(as.character(design$Run), again$design$Run)
        if (a$prot) {
          data <- materializeDIATable(reopened$.context, reopened$.context$snapshot$design_current)
          expect_true(all(c("uxr_renamed", "uxr_second") %in% data$Run), info = lane_id)
        }
      })
      closeDIAStateAdapter(reopened)
    })
  }
})

test_that("an error at the end of a reset puts the typed formula back", {
  for (lane_id in c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc")) {
    uxrgLane(lane_id, function(a) {
      typed <- "~ 0 + group + replicates"
      for (scope in c("all", "formula")) {
        a$set(formula_string = typed)
        notes <- uxrgGuard(a, a$reset(scope), fail = TRUE)
        expect_true(any(grepl("The reset did not finish", notes, fixed = TRUE)), info = paste(lane_id, scope))
        expect_identical(a$formula(), typed, info = paste(lane_id, scope))
      }
      # a reset that succeeds still gives the formula of the imported project
      a$reset("formula")
      expect_false(identical(a$formula(), typed), info = lane_id)
    })
  }
})

test_that("a failed rename or another reset writes nothing to the formula box", {
  for (lane_id in c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc")) {
    uxrgLane(lane_id, function(a) {
      sent <- new.env(parent = emptyenv())
      sent$formulas <- character()
      update <- shiny::updateTextInput
      testthat::local_mocked_bindings(updateTextInput = function(session, inputId, ...) {
        if (identical(inputId, "formula_string")) sent$formulas <- c(sent$formulas, list(...)$value)
        update(session, inputId, ...)
      }, .package = "shiny")
      a$set(formula_string = "~ 0 + group + replicates")
      notes <- uxrgGuard(a, a$rename(a$runs()[[1L]], "uxr_renamed"), fail = TRUE)
      expect_true(any(grepl("The rename did not finish", notes, fixed = TRUE)), info = lane_id)
      for (scope in c("sample_names", "removed_samples", "contrasts", "factors")) {
        notes <- uxrgGuard(a, a$reset(scope), fail = TRUE)
        expect_true(any(grepl("The reset did not finish", notes, fixed = TRUE)), info = paste(lane_id, scope))
      }
      expect_identical(sent$formulas, character(), info = lane_id)
      # "All changes" failing before it reaches the formula writes nothing either
      if (grepl("^prot", lane_id)) testthat::with_mocked_bindings(a$reset("all"),
        applyProtDesignRemovedSamplesUpdate = function(...) stop("boom"), .package = "MultiScholaR")
      expect_identical(sent$formulas, character(), info = lane_id)
      uxrgGuard(a, a$reset("all"), fail = TRUE)
      expect_identical(utils::tail(sent$formulas, 1L), "~ 0 + group + replicates", info = lane_id)
    })
  }
})

test_that("a table held in memory only is put back after an error", {
  adapter <- omicsDesignDiaLongAdapter()
  table <- data.frame(Run = c("a", "b"), Precursor.Quantity = c(1, 2))
  shiny::testServer(function(input, output, session) NULL, {
    held <- shiny::reactiveVal(table)
    state <- list(data_cln = function(value) if (missing(value)) held() else held(value))
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL),
      removeModal = function(...) invisible(NULL), .package = "shiny")
    runOmicsDesignGuardedEdit(state, adapter, "rename", function() {
      state$data_cln(data.frame(Run = c("c", "b"), Precursor.Quantity = c(1, 2)))
      stop("boom")
    })
    expect_identical(shiny::isolate(held()), table)
  })
})
