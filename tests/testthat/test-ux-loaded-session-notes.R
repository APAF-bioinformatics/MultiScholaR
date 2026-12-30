# What the files say after an older lipid or metabolite session is loaded: only what the session holds.

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    prefix <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]
    lacking <- "The steps before the loaded state are not listed, because the loaded session does not hold them."

    loadedOwner <- function(root, env = parent.frame()) {
        session <- omicsOwnerSession()
        object <- if (omic == "lipidomics") omicsOwnerLipidObject() else omicsOwnerMetabObject()
        workflow <- list2env(list(state_update_trigger = NULL, config_list = list(threshold = 0.5),
            design_matrix = object@design_matrix))
        workflow$state_manager <- createDIASessionOwner(workflow, list(source_dir = root), session, omic_type = omic)
        shiny::withReactiveDomain(session, bindWorkflowOwnerTypeAtDesign(workflow, toupper(omic)))
        value <- list(r6_current_state_name = paste0(prefix, "_correlation_filtered"), current_s4_object = object,
            design_matrix = object@design_matrix, config_list = list(threshold = 0.5), omic_type = omic,
            experiment_label = "legacy")
        suppressWarnings(shiny::withReactiveDomain(session, ingestWorkflowOmicsLegacySession(value, workflow, root, omic)))
        withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = env)
        workflow
    }
    study <- function(workflow, env = parent.frame()) {
        folder <- withr::local_tempdir(.local_envir = env)
        utils::capture.output(suppressMessages(suppressWarnings(createWorkflowArgsFromConfig("loaded",
            source_dir_path = folder, final_s4_object = getWorkflowStateReference(workflow$state_manager),
            workflow_data = list(state_manager = workflow$state_manager, config_list = list()), omic_type = omic))))
        readLines(file.path(folder, "study_parameters.txt"))
    }

    test_that(sprintf("%s: after a load, the standards picked by hand are not stated as none", omic), {
        skip_if_not(workflowOwnerCapable())
        workflow <- loadedOwner(withr::local_tempdir())
        out <- withr::local_tempdir()
        binding <- omicsDeclarationBindings()[[omic]]
        expect_true(writeOmicsIntegrationInput(binding, workflow$state_manager, out))
        manifest <- jsonlite::read_json(file.path(out, "integration_input.json"))
        rule <- manifest$internal_standards
        expect_true(all(c("selected_by_hand", "selected_count") %in% names(rule)))
        expect_null(rule$selected_by_hand)
        expect_null(rule$selected_count)
    })

    test_that(sprintf("%s: after a load, study_parameters.txt says that earlier steps are not listed", omic), {
        skip_if_not(workflowOwnerCapable())
        workflow <- loadedOwner(withr::local_tempdir())
        expect_identical(sum(study(workflow) == lacking), 1L)
    })
})
