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
