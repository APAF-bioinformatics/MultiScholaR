# B4 (re-audit of b29781f9): a saved design folder opened in the running modules. Values are by sample: each sample is
# the imported one whose quantities it holds.

# One lane to the lane step `until`, with the Design page's controls as `a`.
uxFix2Lane <- function(lane_id, until, actions) {
  kit247Lane(lane_id, until, function(api, probe) {
    prot <- identical(probe$lane$omic_type, "proteomics")
    tab <- if (prot) "design_matrix-" else "design-"
    b <- function(name) paste0(tab, "builder-", name)
    set <- function(...) {
      v <- list(...)
      names(v) <- b(names(v))
      api$set(v)
    }
    click <- function(name) kit247Click(api, b(name))
    a <- list(api = api, probe = probe, set = set, click = click,
      runs = function() setdiff(api$choices(b("selected_runs")), ""),
      rename = function(from, to) {
        set(sample_to_rename = from, new_sample_name = to)
        click("rename_sample")
      },
      save = function() {
        probe$clear_notes()
        click("save_results")
        probe$flush()
        probe$notes()
      },
      undo = function() {
        probe$clear_notes()
        set(reset_scope = "last_save")
        click("reset_changes")
        click("confirm_reset")
        probe$notes()
      },
      contrast = function(x, y) {
        set(contrast_group1 = x, contrast_group2 = y)
        click("add_contrast")
      },
      import = function(folder) {
        probe$clear_notes()
        api$set(list(`design_matrix-import_dir_text` = folder, `design_matrix-import_taxon_id` = 9606L,
          `design_matrix-import_organism_name` = "Homo sapiens"))
        kit247Click(api, "design_matrix-confirm_import")
        probe$flush()
        probe$notes()
      })
    api$set(stats::setNames(list("design"), api$tabs))
    actions(a)
  })
}

# Each sample's quantities of a bus table as one number.
uxFix2Sums <- function(a, field) {
  manager <- shiny::isolate(a$api$workflow_data$state_manager)
  table <- shiny::isolate(withDIAStateScope(manager, function() {
    as.data.frame(resolveDIAOwnedValue(a$api$workflow_data[[field]]))
  }))
  quantity <- intersect(c("Precursor.Normalised", "Precursor.Quantity", "Abundance", "Intensity"), names(table))[[1L]]
  sums <- tapply(table[[quantity]], as.character(table$Run), sum, na.rm = TRUE)
  stats::setNames(as.numeric(sums), names(sums))
}

# The design on the bus with each named sample's values, by name.
uxFix2Held <- function(a) {
  design <- as.data.frame(a$probe$bus("design_matrix"))
  design <- design[order(design$Run), ]
  data.frame(run = as.character(design$Run), group = as.character(design$group),
    sum = signif(unname(uxFix2Sums(a, "data_cln")[as.character(design$Run)]), 10))
}

# The lane's design, a swap or a rotation over the groups, saved; the saved folder copied.
uxFix2SavedFolder <- function(kind, then = function(a, kept) NULL, lane_id = "prot_lfq") {
  kept <- new.env()
  uxFix2Lane(lane_id, "import", function(a) {
    design <- guiEntryReadDesign(a$api)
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
    a$contrast(names(groups)[[1L]], names(groups)[[2L]])
    a$set(formula_string = "~ 0 + group")
    x <- groups[[1L]][[1L]]
    y <- groups[[2L]][[1L]]
    z <- groups[[2L]][[2L]]
    if (kind == "swap") {
      a$rename(x, "tmp")
      a$rename(y, x)
      a$rename("tmp", y)
    } else {
      a$rename(x, "tmp")
      a$rename(y, x)
      a$rename(z, y)
      a$rename("tmp", z)
    }
    kept$imported <- signif(uxFix2Sums(a, "data_tbl"), 10)
    a$save()
    kept$saved <- uxFix2Held(a)
    kept$groups <- names(groups)
    kept$record <- shiny::isolate(a$api$workflow_data$design_renames)
    kept$folder <- tempfile("ux-fix2-folder-")
    dir.create(kept$folder)
    file.copy(list.files(a$probe$paths$source_dir, "\\.(tab|json|ini|txt)$", full.names = TRUE), kept$folder)
    then(a, kept)
  })
  kept
}

uxFix2DropRecord <- function(folder) {
  path <- file.path(folder, "manifest.json")
  manifest <- jsonlite::read_json(path)
  manifest$sample_renames <- NULL
  jsonlite::write_json(manifest, path, auto_unbox = TRUE, pretty = TRUE)
}

test_that("B4: a folder with a swap or rotation, saved without Undo, keeps every sample's values and group", {
  for (kind in c("swap", "rotation")) {
    for (with_record in c(TRUE, FALSE)) {
      info <- paste(kind, if (with_record) "with record" else "without record")
      kept <- uxFix2SavedFolder(kind)
      # The saved design really does move values between names.
      expect_false(isTRUE(all.equal(unname(kept$imported[kept$saved$run]), kept$saved$sum)), info = info)
      if (!with_record) uxFix2DropRecord(kept$folder)
      uxFix2Lane("prot_lfq", "import", function(a) {
        a$import(kept$folder)
        expect_setequal(a$runs(), kept$saved$run)
        a$contrast(kept$groups[[2L]], kept$groups[[1L]])
        a$set(formula_string = "~ 0 + group")
        notes <- a$save()
        expect_true(any(grepl("saved successfully", notes, fixed = TRUE)), info = info)
        expect_identical(uxFix2Held(a), kept$saved, info = info)
        manifest <- jsonlite::read_json(file.path(a$probe$paths$source_dir, "manifest.json"))
        if (with_record) {
          expect_identical(unlist(manifest$sample_renames)[order(names(manifest$sample_renames))],
            kept$record$renames[order(names(kept$record$renames))], info = info)
        } else expect_null(manifest$sample_renames, info = info)
        a$undo()
        a$save()
        expect_identical(uxFix2Held(a), kept$saved, info = info)
      })
    }
  }
})

test_that("B4: the same folder opened over its own saved project takes its names and table (older project)", {
  uxFix2SavedFolder("swap", function(a, kept) {
    for (id in c("cleanup", "intensity", "peptide_qc", "rollup", "protein_qc", "norm", "correlation")) {
      step <- a$probe$steps[[id]]
      if (is.null(step)) next
      if (!is.null(step$tab)) a$api$set(stats::setNames(list(step$tab), a$probe$tabs))
      step$run(a$api)
      a$probe$flush()
    }
    a$api$set(stats::setNames(list("design"), a$api$tabs))
    a$api$workflow_data$design_renames <- NULL
    notes <- a$import(kept$folder)
    expect_true(any(grepl("nothing changed", notes, fixed = TRUE)), info = paste(notes, collapse = " | "))
    expect_setequal(a$runs(), kept$saved$run)
    expect_identical(signif(uxFix2Sums(a, "data_tbl")[kept$saved$run], 10),
      stats::setNames(kept$saved$sum, kept$saved$run))
    expect_identical(shiny::isolate(a$api$workflow_data$design_renames), kept$record)
    notes <- a$undo()
    expect_false(any(grepl("was not restored", notes, fixed = TRUE)))
    a$save()
    expect_identical(uxFix2Held(a), kept$saved)
  })
})

test_that("B4: a saved folder opened in a new project without data lists its samples and saves", {
  kept <- uxFix2SavedFolder("swap")
  first <- vapply(guiEntrySteps(guiEntryLane("prot_lfq")), `[[`, "", "id")[[1L]]
  uxFix2Lane("prot_lfq", first, function(a) {
    if (!is.null(a$probe$bus("data_tbl"))) a$api$workflow_data$data_tbl <- NULL
    a$import(kept$folder)
    expect_setequal(a$runs(), kept$saved$run)
    a$contrast(kept$groups[[2L]], kept$groups[[1L]])
    a$set(formula_string = "~ 0 + group")
    notes <- a$save()
    expect_true(any(grepl("saved successfully", notes, fixed = TRUE)), info = paste(notes, collapse = " | "))
    expect_identical(uxFix2Held(a), kept$saved)
  })
})

test_that("after the real commit the record is on the bus and in manifest.json, in every omic", {
  for (lane_id in c("prot_lfq", "prot_tmt", "prot_dia", "prot_dia_limpa", "lipid_canonical", "metab_lc", "trx_screen")) {
    if (identical(lane_id, "prot_dia_limpa") && !requireNamespace("limpa", quietly = TRUE)) next
    uxFix2Lane(lane_id, "design", function(a) {
      record <- shiny::isolate(a$api$workflow_data$design_renames)
      expect_true(record$from_original, info = lane_id)
      expect_length(record$renames, 0L)
      manifest <- jsonlite::read_json(file.path(a$probe$paths$source_dir, "manifest.json"))
      expect_true("sample_renames" %in% names(manifest), info = lane_id)
    })
  }
})

# B5 (re-check of 5369b75e): a project of an earlier version (no rename record) with two samples' names swapped across
# the groups, its data imported again with changed values. What Undo and Save give is checked by value.
uxFix2ChangedData <- function(code) {
  home <- environment(kit247Lane)
  original <- get("guiEntryFixtureDir", home)
  on.exit(assign("guiEntryFixtureDir", original, home))
  dir <- tempfile("ux-fix2-data-")
  dir.create(dir)
  assign("guiEntryFixtureDir", function(lane) {
    if (!length(list.files(dir))) file.copy(list.files(original(lane), full.names = TRUE), dir)
    dir
  }, home)
  # the same samples, one row fewer
  code(function(lane_id) {
    file <- file.path(dir, guiEntryLane(lane_id)$seed_file)
    lines <- readLines(file)
    writeLines(lines[-length(lines)], file)
  })
}

# What a restart leaves of an earlier version's project: the design, no rename record, nothing remembered of the save.
uxFix2AsOlder <- function(a) {
  a$api$workflow_data$design_renames <- NULL
  manager <- shiny::isolate(a$api$workflow_data$state_manager)
  manager$.context$kit247_design_compared <- NULL
}

uxFix2ImportAgain <- function(a) {
  a$api$set(stats::setNames(list("setup"), a$api$tabs))
  a$probe$steps$import$run(a$api)
  kit247Click(a$api, "setup_import-process_data")
  a$probe$flush()
  a$api$set(stats::setNames(list("design"), a$api$tabs))
  a$set(formula_string = "~ 0 + group")
}

test_that("B5: an older project's data imported again keeps each name's sample through Undo and Save", {
  for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq", "prot_lfq_fragpipe")) {
    if (identical(lane_id, "prot_dia_limpa") && !requireNamespace("limpa", quietly = TRUE)) next
    uxFix2ChangedData(function(change) {
      uxFix2SavedFolder("swap", function(a, kept) {
        sample <- names(kept$imported)[match(kept$saved$sum, unname(kept$imported))]
        uxFix2AsOlder(a)
        change(lane_id)
        uxFix2ImportAgain(a)
        now <- signif(uxFix2Sums(a, "data_tbl"), 10)
        expect_false(isTRUE(all.equal(sort(unname(now)), sort(unname(kept$imported)))), info = lane_id)
        notes <- a$undo()
        expect_false(any(grepl("was not restored", notes, fixed = TRUE)), info = lane_id)
        a$save()
        expect_identical(uxFix2Held(a), data.frame(run = kept$saved$run, group = kept$saved$group,
          sum = unname(now[sample])), info = lane_id)
      }, lane_id = lane_id)
    })
  }
})

test_that("B5: after data with other values is imported, Save does not say that nothing changed", {
  uxFix2ChangedData(function(change) {
    uxFix2SavedFolder("swap", function(a, kept) {
      for (id in c("cleanup", "intensity", "peptide_qc", "rollup", "protein_qc", "norm")) {
        step <- a$probe$steps[[id]]
        if (is.null(step)) next
        if (!is.null(step$tab)) a$api$set(stats::setNames(list(step$tab), a$probe$tabs))
        step$run(a$api)
        a$probe$flush()
      }
      uxFix2AsOlder(a)
      change("prot_lfq")
      uxFix2ImportAgain(a)
      a$undo()
      notes <- a$save()
      expect_false(any(grepl("nothing changed", notes, fixed = TRUE)), info = paste(notes, collapse = " | "))
    })
  })
})

test_that("B5: names that the earlier tables cannot tell are recorded as unknown, and Undo refuses", {
  workflow <- shiny::reactiveValues(design_matrix = data.frame(Run = c("a", "b"), group = c("x", "y")),
    data_tbl = data.frame(Run = c("a", "b"), Intensity = c(1, 2)), column_mapping = list(run_col = "Run",
      quantity_col = "Intensity"))
  rememberProtDesignBeforeImport(workflow)
  record <- shiny::isolate(workflow$design_renames)
  expect_false(record$from_original)
  expect_false(omicsDesignRecordKnown(record, list()))
  # a record already held is kept
  held <- list(renames = c(a = "b", b = "a"), from_original = TRUE)
  workflow$design_renames <- held
  rememberProtDesignBeforeImport(workflow)
  expect_identical(shiny::isolate(workflow$design_renames), held)
})

test_that("B5: lipid, metabolite and RNA: an older project's data imported again is not given the earlier names", {
  for (lane_id in c("lipid_canonical", "metab_lc", "trx_screen")) {
    uxFix2Lane(lane_id, "import", function(a) {
      design <- guiEntryReadDesign(a$api)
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
      a$contrast(names(groups)[[1L]], names(groups)[[2L]])
      a$set(formula_string = "~ 0 + group")
      x <- groups[[1L]][[1L]]
      y <- groups[[2L]][[1L]]
      a$rename(x, "tmp")
      a$rename(y, x)
      a$rename("tmp", y)
      a$save()
      saved <- as.data.frame(a$probe$bus("design_matrix"))
      uxFix2AsOlder(a)
      a$api$set(stats::setNames(list("import"), a$api$tabs))
      a$probe$clear_notes()
      a$probe$steps$import$run(a$api)
      kit247Click(a$api, "import-process_import")
      a$probe$flush()
      expect_true(any(grepl("not in use yet", a$probe$notes(), fixed = TRUE)), info = lane_id)
      a$api$set(stats::setNames(list("design"), a$api$tabs))
      notes <- a$undo()
      expect_true(any(grepl("was not restored", notes, fixed = TRUE)), info = paste(lane_id, notes, collapse = " | "))
      expect_identical(as.data.frame(a$probe$bus("design_matrix")), saved, info = lane_id)
    })
  }
})

test_that("a folder record that names a sample the data do not hold is not used", {
  folder <- withr::local_tempdir()
  write <- function(renames) jsonlite::write_json(list(sample_renames = renames), file.path(folder, "manifest.json"),
    auto_unbox = TRUE)
  write(list(s1 = "s2", s2 = "s1"))
  held <- omicsDesignFolderMapping(list(), folder, c("s1", "s2"))
  expect_identical(held$record$renames, c(s1 = "s2", s2 = "s1"))
  write(list(s1 = "nobody", s2 = "s1"))
  refused <- omicsDesignFolderMapping(list(), folder, c("s1", "s2"))
  expect_true(refused$record$unreadable)
  expect_length(refused$record$renames, 0L)
  expect_null(refused$mapping$folder_renames)
})

test_that("the project's own folder keeps how its data were imported; another folder does not", {
  uxFix2SavedFolder("swap", function(a, kept) {
    choices <- function() {
      manager <- shiny::isolate(a$api$workflow_data$state_manager)
      shiny::isolate(withDIAStateScope(manager, function() getDIAImportMetadata(manager)$import_summary$import_options))
    }
    before <- choices()
    expect_false(is.null(before))
    a$import(a$probe$paths$source_dir)
    expect_identical(choices(), before)
    a$import(kept$folder)
    expect_null(choices())
  })
})

test_that("data imported while a design is held are said to be not in use; a first import says nothing", {
  said <- character()
  notify <- function(ui, ...) said <<- c(said, ui)
  expect_false(showOmicsDesignDataPending(shiny::reactiveValues(), notify))
  expect_length(said, 0L)
  expect_true(showOmicsDesignDataPending(shiny::reactiveValues(design_matrix = data.frame(Run = "a")), notify))
  expect_match(said, "not in use yet", fixed = TRUE)
})

test_that("no omic says the design was saved when the save is refused (formula without a batch; read-only folder)", {
  success <- "saved successfully|Design saved|Comparisons saved"
  for (lane_id in c("prot_lfq", "lipid_canonical", "metab_lc", "trx_screen")) {
    for (case in c("formula", "read-only")) {
      # RNA's design does not use the formula: such a save is not refused.
      if (lane_id == "trx_screen" && case == "formula") next
      info <- paste(lane_id, case)
      uxFix2Lane(lane_id, "import", function(a) {
        design <- guiEntryReadDesign(a$api)
        if (identical(a$probe$lane$omic_type, "proteomics")) {
          design$sample <- e2e_match_available_values(design$sample, a$runs())
        }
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
        a$contrast(names(groups)[[1L]], names(groups)[[2L]])
        a$set(formula_string = if (case == "formula") "~ 0 + batch" else "~ 0 + group")
        if (case == "read-only") {
          folder <- a$probe$paths$source_dir
          mode <- file.mode(folder)
          on.exit(Sys.chmod(folder, mode))
          Sys.chmod(folder, "0500")
        }
        notes <- a$save()
        expect_false(any(grepl(success, notes)), info = paste(info, paste(notes, collapse = " | ")))
        expect_true(any(a$probe$note_types() %in% c("error", "warning")), info = paste(info, paste(notes, collapse = " | ")))
      })
    }
  }
})

# B6: a reopened lipidomics or metabolomics project lists its design; the same data are then imported again. The design
# is laid on them through the record the project's own manifest.json holds for that very design, never by name alone.
uxB6Design <- function(run, group) {
  data.frame(Run = run, group = group, factor1 = group, factor2 = NA_character_, factor3 = NA_character_,
    batch = NA_character_, replicates = seq_along(run), tech_reps = NA_integer_, stringsAsFactors = FALSE)
}

# A project folder holding `design` and a manifest recording `renames` (NULL: a manifest without a record).
uxB6Project <- function(design, renames) {
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  manifest <- list(design_matrix_path = "design_matrix.tab")
  if (!is.null(renames)) manifest$sample_renames <- as.list(renames)
  jsonlite::write_json(manifest, file.path(dir, "manifest.json"), auto_unbox = TRUE)
  dir
}

# The reopened project: the session is loaded (the bus holds no design), then the imported table has `samples`.
uxB6Reopened <- function(loaded, sourceDir, samples) {
  testthat::local_mocked_bindings(readWorkflowHeadDesignForKeyCheck = function(manager) list(design = loaded))
  workflow <- new.env()
  workflow$state_manager <- structure(list(), class = "DIAStateAdapter")
  showOmicDaLoadedDesign(workflow, NULL, sourceDir)
  workflow$column_mapping <- list(sample_columns = samples)
  said <- character()
  list(workflow = workflow, shown = omicsDesignPrefillDesign(workflow, function(text, ...) said <<- c(said, text)),
    said = said)
}

uxB6Groups <- function(design) stats::setNames(design$group, design$Run)[order(design$Run)]

test_that("B6: names swapped between groups come back on the imported samples they belong to", {
  samples <- c("WT_1", "WT_2", "KO_1", "KO_2")
  original <- uxB6Design(samples, c("WT", "WT", "KO", "KO"))
  swapped <- original
  swapped$Run <- c("KO_1", "WT_2", "WT_1", "KO_2")
  dir <- uxB6Project(swapped, c(WT_1 = "KO_1", KO_1 = "WT_1"))
  after <- uxB6Reopened(swapped, dir, samples)
  expect_identical(uxB6Groups(after$shown), uxB6Groups(original))
  expect_identical(after$workflow$design_renames$renames, c(WT_1 = "KO_1", KO_1 = "WT_1"))
  expect_identical(after$said, character(0))
  # the next save is compared with the design as it was loaded, not with the one laid on the new data
  expect_identical(after$workflow$design_matrix, swapped)
})

test_that("B6: a plain rename and a removed sample are matched by value", {
  samples <- c("WT_1", "WT_2", "KO_1", "KO_2")
  saved <- uxB6Design(c("control_one", "KO_1", "KO_2"), c("WT", "KO", "KO"))
  dir <- uxB6Project(saved, c(WT_1 = "control_one"))
  after <- uxB6Reopened(saved, dir, samples)
  expect_identical(uxB6Groups(after$shown), uxB6Groups(uxB6Design(c("WT_1", "KO_1", "KO_2"), c("WT", "KO", "KO"))))
})

test_that("B6: without a record of that very design nothing is filled in, and the page says so", {
  samples <- c("WT_1", "WT_2", "KO_1", "KO_2")
  design <- uxB6Design(samples, c("WT", "WT", "KO", "KO"))
  none <- stats::setNames(character(0), character(0))
  other <- design
  other$group <- c("WT", "KO", "WT", "KO")
  folders <- list(missing_record = uxB6Project(design, NULL), other_design = uxB6Project(other, c(WT_1 = "KO_1")),
    no_folder = NULL)
  for (case in names(folders)) {
    after <- uxB6Reopened(design, folders[[case]], samples)
    expect_null(after$shown, label = case)
    expect_match(after$said, "does not record which sample", fixed = TRUE, label = case)
  }
  # a record of no renames is a record: the names are the imported ones
  expect_identical(uxB6Reopened(design, uxB6Project(design, none), samples)$shown$Run, samples)
  expect_null(omicsDesignSavedOnTables(design, NULL, list(sample_columns = samples)))
})

test_that("B6: the load takes the record with the design only when it puts the design on the bus", {
  design <- uxB6Design(c("WT_1", "KO_1"), c("WT", "KO"))
  held <- list(renames = c(a = "WT_1"), from_original = TRUE)
  testthat::local_mocked_bindings(readWorkflowHeadDesignForKeyCheck = function(manager) stop("not read"))
  workflow <- new.env()
  workflow$state_manager <- structure(list(), class = "DIAStateAdapter")
  workflow$design_matrix <- design
  workflow$design_renames <- held
  showOmicDaLoadedDesign(workflow, NULL, uxB6Project(design, c(b = "KO_1")))
  expect_identical(workflow$design_renames, held)
})

test_that("B6: a design the load left on the bus without its record gets the project's record", {
  design <- uxB6Design(c("KO_1", "WT_2", "WT_1", "KO_2"), c("WT", "WT", "KO", "KO"))
  testthat::local_mocked_bindings(readWorkflowHeadDesignForKeyCheck = function(manager) stop("not read"))
  workflow <- new.env()
  workflow$state_manager <- structure(list(), class = "DIAStateAdapter")
  workflow$design_matrix <- design
  showOmicDaLoadedDesign(workflow, NULL, uxB6Project(design, c(WT_1 = "KO_1", KO_1 = "WT_1")))
  expect_identical(workflow$design_renames$renames, c(WT_1 = "KO_1", KO_1 = "WT_1"))
  expect_true(workflow$design_renames$from_original)
  expect_identical(workflow$design_matrix, design)
})

# Data imported before "Load Filtered Session" are replaced by the loaded session; the builder's reference to them can no
# longer be read. The saved design is listed, and the page then holds no data (as when nothing was imported).
test_that("a loaded design is shown when the data imported before the load can no longer be read", {
  shiny::isolate({
    design <- data.frame(Run = c("s1", "s2"), group = c("WT", "KO"), replicates = c(1, 1))
    blank <- data.frame(Run = c("s1", "s2"), group = NA_character_)
    state <- list(design_matrix = shiny::reactiveVal(blank), data_cln = shiny::reactiveVal("stale"),
      sample_names = shiny::reactiveVal(c("s1", "s2")), groups = shiny::reactiveVal(character()),
      factors = shiny::reactiveVal(character()), contrasts = shiny::reactiveVal(NULL),
      removed_samples = shiny::reactiveVal(character()), renames = shiny::reactiveVal(character()),
      saved_design = function() list(design_matrix = design, contrasts_tbl = NULL, config_list = list()))
    adapter <- list(read_data = function(value) {
      if (identical(value(), "stale")) cli::cli_abort("invalid hydration reference", class = "saved_entity_scope")
      value()
    })
    restored <- restoreOmicsDesignFromSession(list(formula = "~ 0 + group"), function() NULL, state, adapter,
      function(value) NULL, notify = function(...) stop("nothing to say"))
    expect_true(restored)
    expect_identical(as.character(state$design_matrix()$group), c("WT", "KO"))
    expect_null(state$data_cln())
    expect_null(state$sample_names())
  })
})
