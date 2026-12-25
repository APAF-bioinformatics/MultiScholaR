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

# Trial merge: an import copies the folder's files into the project (lane designio); the project's earlier record
# must not stay beside them when the folder brings none, or names would be paired with the wrong samples.
test_that("an imported folder without manifest.json leaves no earlier rename record in the project", {
  for (wide in c(FALSE, TRUE)) {
    project <- withr::local_tempdir()
    folder <- withr::local_tempdir()
    design <- data.frame(Run = c("s1", "s2"), group = c("a", "b"))
    jsonlite::write_json(list(sample_renames = list(s1 = "s2", s2 = "s1")), file.path(project, "manifest.json"),
      auto_unbox = TRUE)
    writeLines("earlier", file.path(project, "design_matrix.tab"))
    utils::write.table(design, file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    if (wide) {
      writeLines("assay1", file.path(folder, "assay_manifest.txt"))
      writeLines("s1\ts2\n1\t2", file.path(folder, "data_cln_assay1.tab"))
    } else {
      writeLines("Run\tx\ns1\t1\ns2\t2", file.path(folder, "data_cln.tab"))
    }
    expect_false(is.null(omicsDesignFolderRenames(project)), info = wide)
    expect_true(writeOmicsImportedDesignFiles(project, file.path(folder, "design_matrix.tab"), design,
      data.frame(contrasts = "a.vs.b=groupa-groupb")), info = wide)
    expect_false(file.exists(file.path(project, "manifest.json")), info = wide)
    expect_null(omicsDesignFolderRenames(project), info = wide)
    # The earlier record is kept with the earlier design it belongs to.
    aside <- list.files(project, pattern = "^earlier_design_", full.names = TRUE)
    expect_length(aside, 1L)
    expect_identical(omicsDesignFolderRenames(aside)$renames, c(s1 = "s2", s2 = "s1"), info = wide)
  }
})
