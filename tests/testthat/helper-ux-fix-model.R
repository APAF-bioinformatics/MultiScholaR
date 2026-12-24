# The lipid or metabolite DA session load's fixture, with a session file whose object records `da_args` under
# `deAnalysisParameters`, as the design step writes it.
omicsDaCoreLikeFixture <- function(omic, da_args, env = parent.frame()) {
  spec <- switch(omic,
    lipid = list(omic_type = "lipidomics", object = module_ci_lipid_da_object, contrasts = module_ci_lipid_da_contrasts,
      session = module_ci_lipid_da_session_data, state_name = "lipid_correlation_filtered",
      binding = lipidomicsDeclarationBinding),
    metab = list(omic_type = "metabolomics", object = module_ci_metab_da_object, contrasts = module_ci_metab_da_contrasts,
      session = module_ci_metab_da_session_data, state_name = "metab_correlation_filtered",
      binding = metabolomicsDeclarationBinding))
  root <- normalizePath(withr::local_tempdir(.local_envir = env))
  paths <- list(source_dir = file.path(root, "source"))
  dir.create(paths$source_dir)
  object <- spec$object()
  bus <- list2env(list(contrasts_tbl = spec$contrasts("multi_group"), design_matrix = object@design_matrix,
    config_list = list()), parent = emptyenv())
  bus <- omicsTestOwner(object, spec$state_name, workflow = bus, omic_type = spec$omic_type, experiment_paths = paths,
    env = env)
  session_load <- omicGuiConfig(spec$omic_type)$da$session_load
  data <- spec$session()
  data$current_s4_object@args <- list(deAnalysisParameters = da_args)
  saveRDS(data, file.path(paths$source_dir, session_load$file))
  list(binding = spec$binding, bus = bus, paths = paths, session_load = session_load)
}

# A lipid or metabolite design folder import into a new workflow (the import refusal and empty-choice tests).
designImportRefusalFixture <- function(omic) {
    if (identical(omic, "lipidomics")) {
        payload <- module_ci_lipid_design_payload(layout = "combined")
        list(payload = payload, workflow = module_ci_lipid_design_workflow(payload), paths = module_ci_lipid_design_paths(),
            write = module_ci_lipid_design_write_import_pack)
    } else {
        payload <- module_ci_metab_design_payload(layout = "combined")
        list(payload = payload, workflow = module_ci_metab_design_workflow(payload), paths = module_ci_metab_design_paths(),
            write = module_ci_metab_design_write_import_pack)
    }
}

# The bus fields the import writes, the owner's history and the files under the source directory.
designImportRefusalWritten <- function(fixture) {
    workflow <- fixture$workflow
    list(design_matrix = workflow$design_matrix, contrasts_tbl = workflow$contrasts_tbl, config_list = workflow$config_list,
        column_mapping = workflow$column_mapping, data_cln = getWorkflowOmicsBusTables(workflow, "data_cln"),
        data_tbl = getWorkflowOmicsBusTables(workflow, "data_tbl"), tab_status = workflow$tab_status,
        history = workflow$state_manager$getHistory(), pending = isDIASessionOwnerPending(workflow$state_manager),
        files = sort(list.files(fixture$paths$source_dir, recursive = TRUE, all.files = TRUE)))
}

# The import as the shared frame runs it (the reader, then the commit), through the real vroom reader.
designImportRefusalRun <- function(omic, fixture, edit = identity) {
    root <- withr::local_tempdir(pattern = "r4-design-import-", .local_envir = parent.frame())
    fixture$write(root, fixture$payload)
    edit(root)
    config <- validateOmicGuiConfig(omicGuiConfig(omic))
    config$design$design_import$qc_baseline <- function(...) invisible(NULL)
    result <- tryCatch(suppressWarnings(suppressMessages(shiny::withReactiveDomain(omicsOwnerSession(), {
        imported <- readOmicsDesignImport(root, config, fixture$paths$source_dir)
        commitOmicsDesignImport(fixture$workflow, imported, fixture$paths$source_dir, config)
    }))), error = function(error) error)
    list(result = result, root = root)
}
