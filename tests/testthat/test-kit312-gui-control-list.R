# KIT-312 section C: the supplied RUV control list is entered once, in the design tab (both design UIs share one frame),
# saved with the design on the bus (`ruv_control_list`), compared by KIT-247's re-save rule, and shown read only in the
# normalisation tab. How each test fails on the base: a function it names is absent there (an error), or the base's
# normalisation tab still carries the editable box and the design tab has none (by value).

kit312GuiOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

kit312GuiHtml <- function(tag) as.character(htmltools::renderTags(tag)$html)

kit312GuiManager <- function(history = list("initial", "lipid_raw_data_s4", "lipid_normalized")) {
    manager <- structure(new.env(parent = emptyenv()), class = "DIAStateAdapter")
    manager$.context <- new.env(parent = emptyenv())
    manager$.context$snapshot <- list(state_history = history)
    manager
}

kit312GuiDesign <- function() {
    data.frame(Run = c("A", "B", "C", "D"), group = c("x", "x", "y", "y"), replicates = c(1L, 2L, 1L, 2L),
        stringsAsFactors = FALSE)
}

test_that("(KIT-312 C1) the design tab of every omic has the control list box; the normalisation tab has none to type in", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    for (omic in kit312GuiOmics) {
        config <- omicGuiConfig(omic)
        design_html <- kit312GuiHtml(mod_omic_design_ui("d", config))
        expect_match(design_html, 'id="d-ruv_control_list"', fixed = TRUE, info = omic)
        expect_match(design_html, "Control features for RUV (optional)", fixed = TRUE, info = omic)
        expect_match(design_html, if (identical(omic, "transcriptomics")) "are not tested for differential expression" else "are not tested for differential abundance", fixed = TRUE, info = omic)
        norm_html <- kit312GuiHtml(mod_omic_norm_ui("norm", config$norm))
        expect_false(grepl('id="norm-ruv_control_list"', norm_html, fixed = TRUE), info = omic)
        expect_match(norm_html, 'id="norm-ruv_control_list_readonly"', fixed = TRUE, info = omic)
    }
})

test_that("(KIT-312 C2) the control list is part of KIT-247's re-save comparison; absent = empty; an import carries none", {
    manager <- kit312GuiManager()
    design <- kit312GuiDesign()
    data <- list(assay = data.frame(id = 1:3, A = 1:3, B = 4:6, C = 7:9, D = 10:12))
    compare <- function(results_list, current_list) {
        results <- list(design_matrix = design, data = data)
        if (!identical(results_list, "no field")) results$ruv_control_list <- results_list
        compareOmicsDesignResult(manager, results, "lipid_raw_data_s4",
            list(design_matrix = design, data = data, ruv_control_list = current_list))
    }
    # an old design re-saved without a list does not prompt
    expect_identical(compare(character(), NULL), "unchanged")
    expect_identical(compare(NULL, NULL), "unchanged")
    expect_identical(compare(c("g1", "g2"), c("g2", "g1")), "unchanged")
    expect_identical(compare("no field", c("g1", "g2")), "unchanged")
    # a changed list is a changed design
    expect_identical(compare(c("g1", "g2", "g3"), c("g1", "g2")), "changed")
    expect_identical(compare("g1", NULL), "changed")
    expect_identical(compare(character(), "g1"), "changed")
})

test_that("(KIT-312 C3) a list change over later steps asks and sets them aside; the remembered commit carries the list", {
    manager <- kit312GuiManager()
    rememberOmicsDesignCommit(manager, kit312GuiDesign(), NULL, NULL, c("g1", "g2"))
    bus <- list(design_matrix = kit312GuiDesign(), data_cln = NULL, ruv_control_list = NULL)
    remembered <- omicsDesignCompared(manager, bus)
    expect_identical(remembered$ruv_control_list, c("g1", "g2"))
    # with nothing remembered the bus's list is the one the save is compared with
    fresh <- omicsDesignCompared(kit312GuiManager(), list(design_matrix = kit312GuiDesign(), data_cln = NULL,
        ruv_control_list = "g9"))
    expect_identical(fresh$ruv_control_list, "g9")
    asked <- NULL
    runOmicsDesignResaveGate(NULL, compareOmicsDesignResult(manager, list(design_matrix = kit312GuiDesign(), data = NULL,
        ruv_control_list = "g1"), "lipid_raw_data_s4", remembered), TRUE, commit = function(cut) NULL,
        unchanged = function() NULL, showModal = function(...) asked <<- TRUE) |>
        tryCatch(omics_design_resave_unconfirmed = function(e) asked <<- "unconfirmed")
    expect_identical(asked, "unconfirmed")
})

test_that("(KIT-312 C4) the saved result carries the box's list; the commit core writes it to the bus", {
    shiny::isolate({
        saved <- shiny::reactiveVal(list(design_matrix = kit312GuiDesign()))
        withList <- omicsDesignResultsWithControlList(saved, list(ruv_control_list = " g2\n\ng1 \ng2"))
        expect_identical(withList()$ruv_control_list, c("g2", "g1"))
        empty <- omicsDesignResultsWithControlList(saved, list(ruv_control_list = ""))
        expect_identical(empty()$ruv_control_list, character())
        none <- omicsDesignResultsWithControlList(shiny::reactiveVal(NULL), list(ruv_control_list = "g1"))
        expect_null(none())
    })
    expect_identical(omicsDesignControlIds(c("g2", "g1", "g2")), c("g2", "g1"))
    expect_null(omicsDesignControlIds(character()))
    expect_null(omicsDesignControlIds(NULL))
})

test_that("(KIT-312 C5) the normalisation tab reads the list from the bus; the box is read only; the run path takes it from there", {
    bus <- list(ruv_control_list = c("P2", "P1"))
    input <- list(ruv_design = "supplied_controls", ruv_k_rule = "num_sv_be", ruv_k_seed = 7)
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    choice <- omicNormRuvDesignChoice(omicNormRuvInput(input, bus), omicNormRuvRunTable("proteomics", "DIA"), "proteomics")
    expect_identical(choice$ruv_control_ids, c("P2", "P1"))
    # nothing on the bus: the run is refused with the list-missing text, which names the design tab
    expect_error(omicNormRuvDesignChoice(omicNormRuvInput(input, list()), omicNormRuvRunTable("proteomics", "DIA"), "proteomics"),
        "design tab", class = "omic_norm_ruv_design_invalid")
    texts <- omicGuiRuvTexts("proteins")
    shown <- kit312GuiHtml(omicNormControlListReadonlyTag(bus$ruv_control_list, texts))
    expect_match(shown, "readonly", fixed = TRUE)
    expect_match(shown, "P2\nP1", fixed = TRUE)
    expect_false(grepl("<input", shown, fixed = TRUE))
    expect_match(kit312GuiHtml(omicNormControlListReadonlyTag(NULL, texts)), "design tab", fixed = TRUE)
})

test_that("(KIT-312 C6) the result line states how many controls were kept through the filters, when the record says so", {
    record <- list(ruv_control_list_count = 5L, ruv_control_list_unmatched = "x", ruv_control_count_kept_by_exemption = 2L)
    expect_identical(omicNormRuvControlList(record)$kept, 2L)
    expect_null(omicNormRuvControlList(list(ruv_control_list_count = 5L, ruv_control_list_unmatched = "x"))$kept)
    texts <- omicGuiRuvTexts("proteins")
    expect_identical(sprintf(texts[["result_list_kept"]], 2L),
        "2 of them were kept through the quality filters although they would otherwise have been removed.")
})

test_that("(KIT-312 C7) the design tab's text is the list's wording for each omic's features", {
    expect_match(omicGuiRuvTexts("lipids")[["control_list_help"]], "^Lipids you list here are kept through")
    expect_identical(omicGuiRuvTexts("genes")[["control_list_design"]], "Control features for RUV (optional)")
    expect_identical(vapply(kit312GuiOmics, omicsDesignControlListFeatures, ""),
        c(proteomics = "proteins", lipidomics = "lipids", metabolomics = "metabolites", transcriptomics = "genes"))
})

test_that("(KIT-312 C8) after a restore with an empty bus list and an empty box, saving the design again is 'unchanged'", {
    # a restored lipid, metab or trx session holds no list on the bus and nothing remembered; the box is empty
    manager <- kit312GuiManager()
    design <- kit312GuiDesign()
    data <- list(assay = data.frame(id = 1:3, A = 1:3, B = 4:6, C = 7:9, D = 10:12))
    bus <- list(design_matrix = design, data_cln = data)
    current <- omicsDesignCompared(manager, bus)
    expect_null(current$ruv_control_list)
    results <- list(design_matrix = design, data = data, ruv_control_list = omicNormParseControlList(""))
    expect_identical(compareOmicsDesignResult(manager, results, "lipid_raw_data_s4", current), "unchanged")
    # a list typed after such a restore is a change
    results$ruv_control_list <- omicNormParseControlList("g1")
    expect_identical(compareOmicsDesignResult(manager, results, "lipid_raw_data_s4", current), "changed")
})

test_that("(KIT-312 C9) a result saved again with the same builder value and only a new list does not fire the commit (characterisation)", {
    fired <- 0L
    shiny::testServer(function(input, output, session) {
        saved <- shiny::reactiveVal(NULL)
        withList <- omicsDesignResultsWithControlList(saved, input)
        shiny::observeEvent(withList(), fired <<- fired + 1L, ignoreNULL = TRUE)
        session$userData$saved <- saved
    }, {
        saved <- session$userData$saved
        session$setInputs(ruv_control_list = "g1")
        saved(list(design_matrix = kit312GuiDesign()))
        session$flushReact()
        expect_identical(fired, 1L)
        session$setInputs(ruv_control_list = "g1\ng2")
        saved(list(design_matrix = kit312GuiDesign()))
        session$flushReact()
        # shiny's reactiveVal does not invalidate on an identical value: the builder must hand over a new result
        # (the shared builder holds the tables by a new reference at each save, KIT-075)
        expect_identical(fired, 1L)
        saved(list(design_matrix = kit312GuiDesign(), data_cln = "new reference"))
        session$flushReact()
        expect_identical(fired, 2L)
    })
})

# C10: the real design tab and builder, driven through their inputs by KIT-247's lane driver (helper-kit247-lane.R): the
# list typed in the box and nothing else changed, then Save with the same design.
kit312ListLane <- function(lane_id, until) {
    kit247Lane(lane_id, until, function(api, probe) {
        lane <- probe$lane
        box <- paste0(if (identical(lane$omic_type, "proteomics")) "design_matrix-" else "design-", "ruv_control_list")
        design <- kit247DesignState(lane)
        out <- list(design = design, initial = probe$bus("ruv_control_list"), modals0 = probe$modals(),
            history0 = probe$history())
        api$set(stats::setNames(list("g1\ng2"), box))
        kit247Resave(api, lane, "same")
        out$modals1 <- probe$modals()
        out$bus_asked <- probe$bus("ruv_control_list")
        kit247Confirm(api, lane)
        probe$flush()
        out$bus_first <- probe$bus("ruv_control_list")
        out$history1 <- probe$history()
        out$status1 <- probe$status()
        # only the list changes; the design is saved again as it is
        api$set(stats::setNames(list("g1\ng2\ng3"), box))
        kit247Resave(api, lane, "same")
        probe$flush()
        out$bus_second <- probe$bus("ruv_control_list")
        out
    })
}

test_that("(KIT-312 C10) the real design tab: a list typed alone and saved with the same design reaches the bus, asks over later steps, and a later list-only save fires again (lipidomics, proteomics)", {
    for (lane_id in c("lipid_canonical", "prot_lfq")) {
        out <- kit312ListLane(lane_id, "correlation")
        expect_null(out$initial, info = lane_id)
        # a list added to an old design with later steps asks first and commits nothing until confirmed
        expect_gt(out$modals1, out$modals0)
        expect_null(out$bus_asked, info = lane_id)
        # confirmed: the later steps are set aside and the bus holds the typed list
        expect_identical(out$bus_first, c("g1", "g2"), info = lane_id)
        expect_identical(utils::tail(out$history1, 1L), out$design, info = lane_id)
        expect_identical(out$status1$quality_control, "pending", info = lane_id)
        # only the list changed: the save fires and the bus holds the new list
        expect_identical(out$bus_second, c("g1", "g2", "g3"), info = lane_id)
    }
})
