# KIT-286 section 6.2 item 3, r1.3: the chain of DIA steps from the Q-value step through differential analysis, one step
# per fresh R process. WRITTEN, NOT RUN (the proof series is sent first; J0 to J3 after it).
#
# Usage (driver, one chain on a prepared store):
#   Rscript docs/qa/workflow-execution/kit/kit-286/chain.R role=driver route=DIA|DIA_LIMPA store=<store dir>
#       out=<dir> launch=inprocess|managed [work=<dir>] [stop_after=<operation>] [plant=none|failure]
#   The driver copies the store to <work>, runs the steps in order on that one copy, each in its own process inside its
#   own cgroup scope (run-scoped.sh), and writes <out>/steps.tsv after every step. A step that is refused or fails ends
#   the chain. The step role is started by the driver: role=step op=<name> store=<dir> params=<rds> out=<json> launch=...
#
# STEPS (the GUI's order; tests/testdata/gui-entry/prot_dia.json and prot_dia_limpa.json; state names from
# tools/profiling/workflow_kit.R:63-110, checked per step against `state_name_expected`):
#   DIA:       peptide_qvalue_filter, peptide_protein_evidence_filter, precursor_rollup, peptide_intensity_filter,
#              minimum_peptides_per_sample, peptide_replicate_filter, peptide_imputation, protein_iq_rollup,
#              [then, unless stopped] protein_accession_cleanup, protein_intensity_filter, protein_duplicate_removal,
#              protein_replicate_filter, normalization-ruv (ruv_mode skip), correlation (pearson-pairs, then
#              pearson-selection at 0.5), da_stage (the DA contrast in process).
#   DIA_LIMPA: peptide_qvalue_filter, precursor_rollup, peptide_log2_matrix, peptide_accession_cleanup, protein_dpc_quant,
#              [then, unless stopped] protein_between_sample_normalisation, protein_peptide_count_filter, correlation,
#              da_stage.
#   NOT APPLICABLE on DIA_LIMPA: normalization-ruv (the route has its own between-sample step; tests/testthat/
#   helper-gui-entry.R:714 sets it only on the other route), the protein accession, intensity, duplicate and replicate
#   filters (the route's protein stage is the two steps above). NOT RUN on DIA_LIMPA: the RUV covariates step (a covariate
#   plot, skip mode; nothing in it grows with groups) and the session export; the DA is run on the correlation-filtered
#   state, the GUI's own source for it only when the covariates step was not run (UNESTABLISHED; the proof shows whether
#   dpcDE accepts that source).
#   The peptide ladder rungs (V5a, V5c) stop at IQ / DPC (stop_after): nothing after the protein rollup grows with the
#   number of distinct peptides (the later tables are protein-level), so they add no information on M.
#
# LAUNCHES:
#   inprocess: the frozen request goes through workflowWorkerMain in this process, then acceptWorkflowActionResult and
#     resumeWorkflowAction on a controller without an application (tests/testthat/helper-workflow-omics-worker.R:10-73).
#     It exercises the worker code and the 8 MiB envelope write (R/utils_workflow_execution.R:1619-1621, :1824).
#   managed: the plain launcher of hosted runners (audit K286-19 (2)): WorkflowExecutionApplication,
#     workflowProcessApplicationConfig(dir, diagnostic = FALSE, port = 0L), newWorkflowExecutionController,
#     beginWorkflowGUIAction, runWorkflowAction, a pollWorkflowAction loop and resumeWorkflowAction
#     (tests/testthat/test-workflow-execution-process.R:366-440). The worker is a separate process with the product's
#     policy. The plain launcher records NO memory (R/utils_workflow_execution.R:1851-1852): the cgroup scope of
#     run-scoped.sh (controller plus worker) is the memory reading. The systemd worker is laptop-only and NOT exercised.
#     A refusal raised in the worker reaches the controller as status worker_failed with the worker's sentence as its
#     error; its class does not travel. The record therefore classes a managed step "refused" when the error text is one
#     of the refusal sentences of R/func_prot_qc_filtering_progress_helpers.R (abortDIASizeLimit), and says so.
#   The da_stage and the correlation composite run in this process on both launches (the controller-side helpers
#   runDIAReferenceDaAnalysis with publish = FALSE, and two dispatches): the managed DA (the GUI's da_publication on the
#   worker) is NOT covered. This is stated in the claim.
#
# PER STEP it records: seconds; peak above baseline (VmHWM minus the baseline VmRSS, peak reset after open); the handoff
# file bytes and every top-level element of the worker's result by name against 8,388,608; the largest NEW entity file the
# step wrote into the store and the store's total growth against the 64 MiB limits of the products (display handoff,
# progress products, volcano display); the accepted result's object.size; the output table's rows against the group-index
# bounds (25,165,824 rows; 20 * rows + 33,554,432 > 536,870,912); the counts hash and the page hashes; the head entity
# before and after (a refused step leaves it unchanged); and the observables of the five assumptions below.
#
# r1.4 (K286-36 to K286-42, K286-40):
#   - A worker-side refusal returns as TEXT only on both launches (the worker writes a handoff with the sentence; the class
#     does not travel): both launches raise a `kit286_step_status` condition and the record classes it "refused" only when
#     the text is one of the four openings of abortDIASizeLimit's sentences AND ends with the exact closing sentence.
#   - RUV: at V4, V4L and V5 (`ruv=default`) the GUI's default is run: DIA normalization-ruv with ruv_mode automatic
#     (the tab's default, R/utils_omic_gui_config.R:2092; UI R/mod_omic_norm_panels.R:130; the shipped design panel is off,
#     R/utils_omic_gui_config.R:1350-1351, so `applyProtNormRuvDesign` returns the settings unchanged,
#     R/mod_prot_norm_workflow_helpers.R:224-226), norm_method cyclicloess (:2088-2089), auto percentages 1 to 20
#     (R/mod_omic_norm_panels.R:138-139), separation max_difference (:141-144), penalty 0.5 (:146), adaptive TRUE (:149),
#     grouping "group", committed as `ruv_corrected` (mod_prot_norm_workflow_helpers.R:792); on DIA_LIMPA the RUV covariates
#     step (protein_ruv_covariates, ruv_mode covariates, the script's method and the default,
#     R/utils_workflow_dia_products.R:1375-1377; parameters from resolveDIARuvCovariatesParameters, shipped [ruvCovariates]
#     defaults) after the correlation filter, committed as `ruv_covariates` (dia_products.R diaRuvCovariatesCommit); the DA's own gate is diaDaRequest (a saved reference, R/utils_workflow_dia_da.R:640-641). The proof keeps skip mode (commits `normalized`,
#     mod_prot_norm_workflow_helpers.R:792) and has one small row per route with the default RUV and publish = TRUE.
#   - da_stage with publish_da=1 runs runDIAReferenceDaAnalysis(publish = TRUE) in process (the unmanaged GUI's path): the
#     result files, the figures and the volcano display product (64 MiB, R/utils_workflow_dia_da.R:1173) are written and
#     measured (largest new entity file). NOT run at size: the managed DA compute (the GUI sends it to the worker under a
#     managed application, R/utils_workflow_dia_da.R:578-579) and the enrichment.
#   - Planted worker failures: P0d (one precursor row duplicated: the rollup stops unclassed in the worker with "duplicate
#     precursor identities", R/utils_workflow_dia_relational_rollup.R:126-128) on both launches; the validator plant (an
#     unknown Q-value parameter) proves the CONTROLLER path on the managed launch (refused before any worker starts) and the
#     worker path in process only. P0e (Protein.Ids entries of 40,000 characters, 140 groups): the Q-value step's result
#     exceeds the 8 MiB result limit (R/utils_workflow_execution.R:1620): attributed `worker_envelope` from the worker's own
#     text "execution handoff must be bounded immutable metadata" (in process: the condition of workflowWorkerMain; managed:
#     the worker's log in the request directory).
#
# ASSUMPTIONS and their observables (a failure of one in the proof is an instrument defect, VAL-54):
#   1. parameters accepted by the validators           -> status is not a validator error (`param_error`).
#   2. a DIA step accepted with no completion_context commits as the GUI's does  -> `state_name` equals `state_name_expected`.
#   3. testthat::local_mocked_bindings works outside a test -> `finish_mock_called` TRUE (the mock replaced the real
#      finishWorkflowExecutionJob; the proof also states the real one was not called).
#   4. figures are published where the project's output folders are -> `output_files` (files under results/ after the step).
#   5. IQ completes on the managed launch              -> the IQ row's status on managed.
#   6. counts and page hashes non-NA where a step has a table -> `table_observed`.
source("docs/qa/workflow-execution/kit/kit-286/common.R")

CHAIN_SCRIPT <- file.path(KIT286_DIR, "chain.R")
WRAPPER <- file.path(KIT286_DIR, "run-scoped.sh")

# INDEPENDENT table of the states the GUI's code commits, written from the code (path:line), not from the chain's own
# context variable. A chain step's recorded `state_name` is compared with this table, never with what the chain supplied.
GUI_STATE_TABLE <- c(
    peptide_qvalue_filter = "qvalue_filtered",                       # R/utils_workflow_dia_state.R:2978
    peptide_protein_evidence_filter = "protein_peptide_filtered",    # R/utils_workflow_dia_qc_rollup.R:294
    precursor_rollup = "precursor_rollup",                           # R/utils_workflow_dia_qc_rollup.R:1345
    peptide_intensity_filter = "intensity_filtered",                 # R/utils_workflow_dia_qc_rollup.R:295
    minimum_peptides_per_sample = "sample_filtered",                 # R/utils_workflow_dia_qc_rollup.R:1805
    peptide_replicate_filter = "replicate_filtered",                 # R/utils_workflow_dia_qc_rollup.R:295
    peptide_imputation = "imputed",                                  # R/utils_workflow_dia_qc_rollup.R:296
    protein_iq_rollup = "protein_s4_created",                        # R/utils_workflow_prot_declarations.R:126
    protein_accession_cleanup = "protein_accession_cleaned",         # R/utils_workflow_prot_declarations.R:198
    protein_intensity_filter = "protein_intensity_filtered",         # R/utils_workflow_prot_declarations.R:304
    protein_duplicate_removal = "duplicates_removed",                # R/utils_workflow_prot_declarations.R:369
    protein_replicate_filter = "protein_replicate_filtered",         # R/utils_workflow_dia_qc_rollup.R:1638
    correlation = "correlation_filtered",                            # R/utils_workflow_dia_products.R:2040
    peptide_log2_matrix = "log2_matrix",                             # R/utils_workflow_prot_declarations.R:601
    peptide_accession_cleanup = "peptide_accession_cleaned",         # R/utils_workflow_prot_declarations.R:812
    protein_dpc_quant = "protein_dpc_quant",                         # R/utils_workflow_prot_declarations.R:1148
    protein_between_sample_normalisation = "protein_normalised",     # R/utils_workflow_prot_declarations.R:1293
    protein_peptide_count_filter = "peptide_count_filtered",         # R/utils_workflow_prot_declarations.R:1335
    protein_ruv_covariates = "ruv_covariates")                       # R/utils_workflow_dia_products.R diaRuvCovariatesCommit (covariates mode)
# normalization-ruv: "normalized" in skip mode, "ruv_corrected" otherwise (R/mod_prot_norm_workflow_helpers.R:792).
guiExpectedState <- function(op, parameters) {
    if (op == "normalization-ruv") return(if (identical(parameters$ruv_mode, "skip")) "normalized" else "ruv_corrected")
    if (op == "da_stage") return(NA_character_)
    unname(GUI_STATE_TABLE[op])
}

# Per-step predictions of what a step produces, listed explicitly (K286-39); a wrong outcome is then unmistakable.
# Steps whose output reference is a peptide table with counts (the accumulator's consumers):
TABLE_STEPS <- c("peptide_qvalue_filter", "peptide_protein_evidence_filter", "precursor_rollup", "peptide_intensity_filter",
    "minimum_peptides_per_sample", "peptide_replicate_filter", "peptide_imputation", "peptide_log2_matrix",
    "peptide_accession_cleanup")
# peptide_replicate_filter is NOT listed: a peptide-group step builds its counts only when it changes the table
# (R/utils_workflow_dia_qc_rollup.R:620-633); on P0 the replicate filter removes nothing (send 4: counts NULL in 3 chains).
COUNTS_STEPS <- c("peptide_qvalue_filter", "peptide_protein_evidence_filter", "precursor_rollup", "peptide_intensity_filter",
    "minimum_peptides_per_sample", "peptide_imputation")
# Steps that publish figures into the project's results folders (a registered operation with a publication role); the
# DA stage only with publish_da=1.
PUBLISH_STEPS <- c("peptide_qvalue_filter", "peptide_protein_evidence_filter", "precursor_rollup", "peptide_intensity_filter",
    "minimum_peptides_per_sample", "peptide_replicate_filter", "peptide_imputation", "protein_iq_rollup",
    "protein_accession_cleanup", "protein_intensity_filter", "protein_duplicate_removal", "protein_replicate_filter",
    "peptide_log2_matrix", "peptide_accession_cleanup", "protein_dpc_quant",
    "protein_between_sample_normalisation", "protein_peptide_count_filter")
# protein_ruv_covariates is NOT listed either: its figures come from a separate figures action after the step
# (R/mod_prot_norm_workflow_helpers.R:441-452; send 7 saw no new file at the step, in process and managed).

# A worker-side refusal arrives as text only. Anchored at both ends: one of the four openings of abortDIASizeLimit's
# sentences AND the exact closing sentence (no other product message ends with it).
REFUSAL_TEXT <- paste0("^(This data set has |The DIA-NN report has more than |The protein annotation of this data set |",
    "One protein group lists ).*Nothing from this step was saved[.]$")
ENVELOPE_TEXT <- "execution handoff must be bounded immutable metadata"

# NA-aware default (the namespace's `%||%` is NULL-only and shadows any local one inside the functions below).
naOr <- function(x, y) if (is.null(x) || !length(x) || is.na(x[[1L]])) y else x

# The ten fields the GUI sends, with the tab's own defaults for every input whether shown or not
# (diaNormalizationRequest, R/utils_workflow_dia_products.R:1041-1044: norm_method, ruv_mode, auto_percentage_min,
# auto_percentage_max, separation_metric, k_penalty_weight, adaptive_k_penalty, ruv_percentage, ruv_k, then `grouping`;
# the values the inputs hold: R/mod_omic_norm_panels.R:130 (mode), :138-139 (1 and 20), :141-144 (max_difference), :146
# (0.5), :149 (TRUE), the manual slider's value ruv$percentage = 5 and the manual k ruv$k = NULL for proteomics,
# R/utils_omic_gui_config.R:2088-2092; the method cyclicloess, :2088-2089). `list(name = NULL)` keeps the name.
normalisationParameters <- function(mode) list(norm_method = "cyclicloess", ruv_mode = mode, auto_percentage_min = 1,
    auto_percentage_max = 20, separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE,
    ruv_percentage = 5, ruv_k = NULL, grouping = "group")

# M-07 (KIT-286 follow-up): `ruv` may carry two more values, "default_na" (today's automatic RUV, as "default") and "design_na" (the shipped default design,
# `ruv_design = "groups_all_features"` named explicitly with the estimated count `num_sv_be`; for DIA_LIMPA the covariates step with the control rule
# `all_features`), both with the peptide imputation SKIPPED (the GUI's own option), so that the scattered missing protein-run cells of a store made
# with `missing=<share>` reach the RUV step (gen-store.R). With "default" and "skip" the steps are unchanged.
chainSteps <- function(route, fasta = NULL, stop_after = NULL, plant = "none", ruv = "skip", publish_da = FALSE) {
    skip_imputation <- ruv %in% c("default_na", "design_na")
    design <- identical(ruv, "design_na")
    if (skip_imputation) ruv <- "default"
    fasta_parameter <- if (!is.null(fasta)) list(fasta_table = fasta) else list()
    qvalue <- list(operation = "peptide_qvalue_filter", parameters = list(qvalue_threshold = 0.01,
        global_qvalue_threshold = 0.01, global_pg_qvalue_threshold = 0.01, proteotypic_only = TRUE,
        confidence_provenance_mode = "diann_main_report"))
    # A planted plain failure: a parameter the validator does not know is refused before any work (not a size refusal).
    if (identical(plant, "failure")) qvalue$parameters$kit286_planted <- 1
    rollup <- list(operation = "precursor_rollup", parameters = list())
    omics <- function(op, parameters, state) list(operation = op, parameters = parameters,
        context = list(state_name = state, config = list(), description = paste("KIT-286 chain:", op)))
    steps <- if (route == "DIA_LIMPA") list(qvalue, rollup,
        list(operation = "peptide_log2_matrix", parameters = list()),
        list(operation = "peptide_accession_cleanup", parameters = c(list(delimiter = ";", aggregation_method = "sum"),
            fasta_parameter)),
        list(operation = "protein_dpc_quant", parameters = list(engine = "fastlimpadpc", dpc_slope = 0.8, chunk = 1000)),
        list(operation = "protein_between_sample_normalisation", parameters = list(norm_method = "none")),
        list(operation = "protein_peptide_count_filter", parameters = list(num_peptides_per_protein_thresh = 1,
            num_peptidoforms_per_protein_thresh = 2)),
        list(operation = "correlation", parameters = list(threshold = 0.5)),
        if (identical(ruv, "default")) omics("protein_ruv_covariates", if (design) get("resolveDIARuvCovariatesParameters", asNamespace("MultiScholaR"))(list(), "group",
            "covariates", ruv_control_rule = "all_features", ruv_k_rule = "num_sv_be") else get("resolveDIARuvCovariatesParameters", asNamespace("MultiScholaR"))(list(), "group",
            "covariates"), "ruv_covariates"),
        list(operation = "da_stage", parameters = list(publish = publish_da))) else
    list(qvalue,
        list(operation = "peptide_protein_evidence_filter", parameters = list(num_peptides_per_protein_thresh = 1,
            num_peptidoforms_per_protein_thresh = 2)),
        rollup,
        list(operation = "peptide_intensity_filter", parameters = list(strict_mode = FALSE, min_reps_per_group = 2,
            min_groups = 2, peptides_intensity_cutoff_percentile = 1, grouping_variable = "group")),
        list(operation = "minimum_peptides_per_sample", parameters = list(peptides_per_sample_cutoff = 1L,
            inclusion_list = character())),
        list(operation = "peptide_replicate_filter", parameters = list(replicate_group_column = "replicates")),
        list(operation = "peptide_imputation", parameters = list(proportion_missing_values = 0.5, skip = skip_imputation)),
        list(operation = "protein_iq_rollup", parameters = list()),
        list(operation = "protein_accession_cleanup", parameters = c(list(delimiter = ";", aggregation_method = "sum"),
            fasta_parameter)),
        list(operation = "protein_intensity_filter", parameters = list(strict_mode = FALSE, min_reps_per_group = 2,
            min_groups = 2, proteins_intensity_cutoff_percentile = 1)),
        list(operation = "protein_duplicate_removal", parameters = list(aggregation_method = "mean")),
        list(operation = "protein_replicate_filter", parameters = list(grouping_variable = "group")),
        if (identical(ruv, "default")) omics("normalization-ruv", if (design) c(normalisationParameters("automatic"), list(ruv_design = "groups_all_features",
            ruv_k_rule = "num_sv_be", ruv_k_seed = NULL)) else normalisationParameters("automatic"), "ruv_corrected") else
            omics("normalization-ruv", normalisationParameters("skip"), "normalized"),
        list(operation = "correlation", parameters = list(threshold = 0.5)),
        list(operation = "da_stage", parameters = list(publish = publish_da)))
    steps <- Filter(Negate(is.null), steps)
    if (!is.null(stop_after)) steps <- steps[seq_len(match(stop_after, vapply(steps, `[[`, "", "operation")))]
    steps
}

conditionRecord <- function(error) list(class = paste(class(error), collapse = " > "),
    message = substr(conditionMessage(error), 1L, 800L))

# The project folders the publication halves write into (tests/testthat/test-kit276-ruv-superseded.R:k276Owner).
chainPaths <- function(root) {
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"),
        protein_qc_dir = file.path(root, "results", "proteomics", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "proteomics", "peptide_qc"),
        da_output_dir = file.path(root, "results", "proteomics", "da_proteins"),
        pathway_dir = file.path(root, "results", "proteomics", "pathway_enrichment"))
    paths$publication_graphs_dir <- file.path(root, "results", "proteomics", "publication_graphs")
    paths$time_dir <- file.path(paths$publication_graphs_dir, "filtering_qc")
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths
}

storeFiles <- function(directory) {
    files <- list.files(directory, recursive = TRUE, full.names = TRUE, all.files = TRUE)
    stats::setNames(file.size(files), files)
}

# --- one step, in this fresh process -------------------------------------------------------------------------------
stepMain <- function() {
    a <- kitArgs()
    op <- a[["op"]]
    launch <- a[["launch"]]
    stopifnot(launch %in% c("inprocess", "managed"))
    spec <- readRDS(a[["params"]])
    parameters <- spec$parameters
    ns <- asNamespace("MultiScholaR")
    harness <- new.env(parent = ns)
    sys.source("tools/profiling/workflow_kit.R", harness)
    snapshot <- file.path(a[["store"]], ".workflow-entities")
    identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
    store <- newWorkflowEntityStore(dirname(snapshot), identity$project_id, identity$workflow_id, max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, reopen = TRUE)
    manager$.context$reference_states <- TRUE
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    paths <- chainPaths(dirname(store$directory))
    manager$.context$experiment_paths <- paths
    state <- new.env(parent = emptyenv())
    state$finish_mock_called <- FALSE
    state$trace <- NULL
    state$trace2 <- NULL
    state$heads <- list()
    state$diagnostic_recompute <- FALSE
    state$last <- NULL
    head_before <- getDIAStateReference(manager)$entity_id
    files_before <- storeFiles(store$directory)
    outputs_before <- list.files(file.path(dirname(store$directory), "results"), recursive = TRUE)
    publication <- list(experiment_label = "kit286", experiment_paths = paths, omic_type = "proteomics")
    controller <- NULL
    if (launch == "inprocess") {
        # As tests/testthat/test-kit276-ruv-superseded.R:86-90 (k276W2Mocks) does (owner$job cleared, the status returned): a swallowed
        # "stale" or "invalid_result" then shows in the receipt instead of vanishing (send 5: "request has no accepted result").
        testthat::local_mocked_bindings(finishWorkflowExecutionJob = function(owner, status) {
            state$finish_mock_called <- TRUE
            owner$job <- NULL
            list(status = status)
        }, .package = "MultiScholaR")
        controller <- WorkflowExecutionController$new()
        controller$manager <- manager
        controller$pid <- Sys.getpid()
        controller$lease <- filelock::lock(tempfile(fileext = ".lock"))
        controller$control <- list(schema = 1L, incarnation = store$identity$incarnation, generation = 1L,
            controller_id = "kit286-chain")
        store$execution_owner <- controller
    } else {
        directory <- tempfile("application-", tmpdir = dirname(store$directory))
        dir.create(directory)
        application <- WorkflowExecutionApplication$new()
        application$config <- workflowProcessApplicationConfig(directory, diagnostic = FALSE, port = 0L)
        application$pid <- Sys.getpid()
        stopifnot(checkWorkflowApplication(application))
        owner <- newWorkflowExecutionController(manager, application)
        on.exit(closeWorkflowExecutionController(owner), add = TRUE)
    }
    # One registered action, on either launch: returns the worker's handoff and the accepted result.
    dispatch <- function(operation, parameters, context = NULL, input = NULL) {
        if (launch == "inprocess") {
            id <- paste0("wfx-", substr(digest::digest(list(tempfile(), operation), algo = "sha256"), 1L, 32L))
            paths_ <- workflowExportPaths(store$directory, id)
            token <- list(request_id = id, incarnation = store$identity$incarnation,
                expected_head = workflowExecutionHead(store)$entity_id, generation = 1L, controller_id = "kit286-chain")
            writeWorkflowExecutionMessage(file.path(paths_$request_dir, "publication-context.rds"), publication)
            writeWorkflowExportJournal(paths_, list(schema = "multischolar.workflow_action.v1", request_id = id,
                status = "admitting", expected_head = token$expected_head, token_hash = digest::digest(token, algo = "sha256")))
            request <- list(schema = 1L, build = workflowExecutionBuildIdentity(), operation = operation,
                input_references = list(state = input %||% getDIAStateReference(manager)), parameters = parameters, token = token,
                owner = store$identity, project_root = dirname(store$directory), directory = paths_$request_dir,
                config = list(mode = "adapters"), worker_cap = 12 * 1024^3)
            request_file <- file.path(paths_$request_dir, "request.rds")
            writeWorkflowExecutionMessage(request_file, request)
            heads <- c(operation = operation, token = token$expected_head)
            worker_error <- NULL
            withr::with_envvar(c(MULTISCHOLAR_WORKFLOW_WORKER = "1"), suppressWarnings(suppressMessages(
                utils::capture.output(tryCatch(withCallingHandlers(workflowWorkerMain(c(request_file,
                    digest::digest(file = request_file, algo = "sha256"))), error = function(e) {
                        # Diagnostic only (send 1 of the proof gave "Run not found in .data" with no location): the
                        # frames where the first error was signalled, before the worker's own handler unwinds them.
                        if (is.null(state$trace)) state$trace <- utils::tail(vapply(sys.calls(), function(x)
                            substr(paste(deparse(x), collapse = " "), 1L, 140L), ""), 30L)
                    }), error = function(e) worker_error <<- conditionMessage(e))))))
            heads[["after_worker"]] <- workflowExecutionHead(store)$entity_id
            state$heads[[length(state$heads) + 1L]] <- heads
            handoff_file <- file.path(paths_$request_dir, "worker-result.rds")
            state$last <- list(paths = paths_)
            # A value above the 8 MiB result limit writes no handoff (R/utils_workflow_execution.R:1620): the worker's own
            # condition text is what is left, and it is kept (K286-41).
            if (!file.exists(handoff_file)) stop(structure(class = c("kit286_step_status", "error", "condition"),
                list(message = naOr(worker_error, "the worker wrote no handoff"), call = NULL, status = "no_handoff")))
            handoff <- readRDS(handoff_file)
            state$last$handoff <- handoff
            if (!identical(handoff$status, "complete") && identical(a[["diag"]], "1")) {
                state$diagnostic_recompute <- TRUE
                # Diagnostic only (sends 1 and 2: the worker's own handler hides where its error arose): re-run the compute
                # half here, under a calling handler, and keep the frames where the first error is signalled.
                entry <- workflowActionSpec(operation)
                tryCatch(withWorkflowStateScope(manager, function() withCallingHandlers(
                    get(entry$handler, mode = "function")(manager, request, entry$default_variant), error = function(e) {
                        if (is.null(state$trace2)) state$trace2 <- utils::tail(vapply(sys.calls(), function(x)
                            substr(paste(deparse(x), collapse = " "), 1L, 160L), ""), 40L)
                    })), error = function(e) NULL)
            }
            if (!identical(handoff$status, "complete")) stop(structure(class = c("kit286_step_status", "error", "condition"),
                list(message = naOr(handoff$error, "the worker did not complete"), call = NULL, status = handoff$status)))
            controller$job <- list(request = list(token = token, operation = operation, config = list(mode = "adapters"),
                parameters = parameters), paths = paths_,
                completion_context = if (!is.null(context)) validateWorkflowOmicsCompletionContext(operation, context))
            receipt <- acceptWorkflowActionResult(controller, handoff[c("schema", "status", "token", "result")])
            state$last$receipt_status <- receipt$status
            if (!identical(receipt$status, "complete")) stop(structure(class = c("kit286_step_status", "error", "condition"),
                list(message = paste("the controller's acceptance ended", naOr(receipt$status, "with no status")), call = NULL,
                    status = receipt$status)))
            accepted <- resumeWorkflowAction(controller, id)
        } else {
            reservation <- beginWorkflowGUIAction(application, manager, operation, publication)
            id <- runWorkflowAction(operation, list(state = input %||% getDIAStateReference(manager)), parameters, owner,
                reservation = reservation,
                completion_context = if (!is.null(context)) validateWorkflowOmicsCompletionContext(operation, context))
            paths_ <- owner$job$paths
            repeat {
                done <- pollWorkflowAction(owner)
                if (!done$status %in% c("admitting", "running")) break
                Sys.sleep(1)
            }
            state$last <- list(paths = paths_, done = done)
            if (!identical(done$status, "complete")) {
                message_text <- naOr(done$error, paste("managed step ended", done$status))
                # No worker sentence (a result above the 8 MiB limit leaves none): read the worker's own log (K286-41).
                logs <- list.files(paths_$request_dir, pattern = "[.](log|out|err|txt)$", recursive = TRUE, full.names = TRUE)
                logged <- unlist(lapply(logs, function(f) tryCatch(readLines(f, warn = FALSE), error = function(e) character())))
                # The plain launcher's worker stderr is <config$root>/worker-<unit>.log, in the application folder, not the
                # request folder (DIAG-KIT-286-p0e-managed). Scanned too, and copied beside the step's record so that it
                # is uploaded (K286-41, row 8).
                app_logs <- list.files(application$config$root, pattern = "^worker-.*[.]log$", full.names = TRUE)
                for (f in app_logs) {
                    logged <- c(logged, tryCatch(readLines(f, warn = FALSE), error = function(e) character()))
                    file.copy(f, paste0(a[["out"]], ".", basename(f)), overwrite = TRUE)
                }
                if (any(grepl(ENVELOPE_TEXT, logged, fixed = TRUE))) message_text <- ENVELOPE_TEXT
                stop(structure(class = c("kit286_step_status", "error", "condition"),
                    list(message = message_text, call = NULL, status = done$status)))
            }
            handoff <- readRDS(file.path(paths_$request_dir, "worker-result.rds"))
            state$last$handoff <- handoff
            accepted <- resumeWorkflowAction(owner, id)
            # The GUI's delivery with no acknowledgement (R/utils_workflow_execution.R:901-907, the omics runner): the
            # reservation is finished "delivered" before the next action of a sequence starts.
            finishWorkflowGUIAction(reservation, "delivered")
        }
        list(handoff = handoff, accepted = accepted)
    }
    base_heap <- kitHeapMiB(gc(full = TRUE, reset = TRUE))
    reset_ok <- kitResetPeak()
    base <- kitProcStatus()
    started <- proc.time()[["elapsed"]]
    output <- NULL
    extra <- list()
    result <- tryCatch({
        if (op == "correlation" && launch == "inprocess") {
            # K286-46: an unmanaged session runs the correlation filter through the app's own entry, in one owner scope, with no
            # worker request or acceptance (R/utils_workflow_dia_products.R:1932-1960; the call as
            # tests/testthat/test-kit276-ruv-superseded.R:147-149 makes it). `norm` holds what the tab's normalisation leaves for
            # diaCorrelationSource (R/utils_workflow_dia_products.R:1969-1974).
            workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list(),
                tab_status = list()))
            norm <- new.env(parent = emptyenv())
            if (identical(manager$workflow_type, "DIA_LIMPA")) norm$normalization_input_reference <- getDIAStateReference(manager) else
                norm$ruv_normalized_obj <- getDIAStateReference(manager)
            extra$inprocess_entry <- TRUE
            extra$head_before_entry <- workflowExecutionHead(store)$entity_id
            runDIAReferenceCorrelation(workflow, norm, paths, parameters$threshold, FALSE, "proteomics", "kit286",
                function() "group", function() list(color_var = "group", shape_var = NULL))
            extra$head_after_entry <- workflowExecutionHead(store)$entity_id
        } else if (op == "correlation") {
            # dispatchProtNormCorrelation (R/mod_prot_norm_workflow_helpers.R:957-993): the source is read once; pairs
            # (diaPearsonPairsParameters(group), no state, a product) and then selection (pairs entity id and threshold, state
            # correlation_filtered) both run on THAT source, one after the other (the first delivered and its reservation
            # finished before the second starts). The managed launch only: the worker composite.
            source <- getDIAStateReference(manager)
            pairs <- dispatch("pearson-pairs", diaPearsonPairsParameters("group"), NULL, source)
            output <- dispatch("pearson-selection", list(pairs = pairs$handoff$result$reference$entity_id,
                threshold = parameters$threshold), list(state_name = "correlation_filtered", config = list(),
                    description = "pearson-selection"), source)
        } else if (op == "da_stage") {
            workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list(),
                tab_status = list()))
            da_data <- new.env(parent = emptyenv())
            da_data$current_s4_object <- getDIAStateReference(manager)
            da_data$contrasts_available <- "grouptreated-groupcontrol"
            settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
            manifest <- runDIAReferenceDaAnalysis(settings, da_data, workflow, paths,
                contrasts = data.frame(contrasts = "grouptreated-groupcontrol", stringsAsFactors = FALSE),
                annotations = data.frame(), publish = isTRUE(parameters$publish))
            extra$da_manifest_bytes <- as.list(kitValueBytes(manifest))
            extra$da_results <- length(manifest$results)
        } else output <- dispatch(op, parameters, spec$context)
        NULL
    }, error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started
    end <- kitProcStatus()
    heap <- kitHeapMiB(gc())
    cgroup <- kitCgroupPeak()
    status <- "completed"
    condition <- NULL
    condition_envelope <- FALSE
    if (inherits(result, "error")) {
        text <- conditionMessage(result)
        refused <- inherits(result, KIT286_REFUSAL_CLASSES) || (inherits(result, "kit286_step_status") && grepl(REFUSAL_TEXT, text))
        if (inherits(result, "kit286_step_status") && grepl(ENVELOPE_TEXT, text, fixed = TRUE)) condition_envelope <- TRUE
        status <- if (refused) "refused" else "failed"
        condition <- conditionRecord(result)
        if (inherits(result, "kit286_step_status")) condition$managed_status <- result$status
    }
    handoff <- state$last$handoff
    files_after <- storeFiles(store$directory)
    new_files <- files_after[setdiff(names(files_after), names(files_before))]
    outputs <- list.files(file.path(dirname(store$directory), "results"), recursive = TRUE)
    record <- list(schema = "kit286.chain-step.v2", operation = op, launch = launch, status = status, condition = condition,
        param_error = identical(status, "failed") && grepl("parameters required or unknown|must be", naOr(condition$message, "")),
        seconds = round(seconds, 2), peak_reset_ok = reset_ok,
        baseline_vmrss_bytes = base[["VmRSS"]], vmhwm_bytes = end[["VmHWM"]],
        peak_above_baseline_bytes = end[["VmHWM"]] - base[["VmRSS"]],
        r_heap_peak_above_baseline_mib = heap[["max_used"]] - base_heap[["used"]],
        cgroup_memory_peak_bytes = as.numeric(cgroup), cgroup_reason = attr(cgroup, "reason"),
        envelope_bound_bytes = KIT286_WORKER_ENVELOPE_BYTES, product_bound_bytes = KIT286_PRODUCT_BYTES,
        head_before = head_before, head_after = tryCatch(getDIAStateReference(manager)$entity_id, error = function(e) NA_character_),
        state_name = tryCatch(manager$current_state, error = function(e) NA_character_),
        workflow_type = tryCatch(manager$workflow_type, error = function(e) NA_character_),
        state_name_expected = guiExpectedState(op, parameters), finish_mock_called = state$finish_mock_called,
        output_files_new = length(setdiff(outputs, outputs_before)), envelope_text = condition_envelope,
        expect_table = op %in% TABLE_STEPS, expect_counts = op %in% COUNTS_STEPS,
        expect_publish = op %in% PUBLISH_STEPS || (op == "da_stage" && isTRUE(parameters$publish)),
        cleanup_applied = tryCatch(naOr(readDIAStateMetadata(manager)$config$cleanup_applied, NA), error = function(e) NA),
        worker_trace = state$trace2, heads = state$heads, diagnostic_recompute = state$diagnostic_recompute, new_entity_files = length(new_files), largest_new_entity_bytes = if (length(new_files)) max(new_files) else 0,
        store_growth_bytes = sum(new_files), extra = extra)
    if (!is.null(output$accepted)) record$accepted_object_bytes <- as.numeric(utils::object.size(output$accepted))
    if (!is.null(handoff) && !is.null(state$last$paths)) {
        file <- file.path(state$last$paths$request_dir, "worker-result.rds")
        record$handoff_file_bytes <- if (file.exists(file)) file.size(file) else NA_real_
        if (!is.null(handoff$result)) {
            record$worker_value_bytes <- as.list(kitValueBytes(handoff$result))
            record$worker_value_max_element_bytes <- max(unlist(record$worker_value_bytes[setdiff(names(record$worker_value_bytes), "TOTAL")]))
        }
    }
    # --- identity and sizes of the output, after the peak was recorded ---
    table_reference <- handoff$result$reference
    record$table_observed <- FALSE
    if (status == "completed" && !is.null(table_reference) && isSavedWorkflowReference(table_reference)) {
        scope <- tryCatch(newWorkflowTableReadScope(store, table_reference), error = function(e) NULL)
        if (!is.null(scope)) {
            record$rows_out <- scope$metadata$rows
            record$group_index_bytes_term <- 20 * scope$metadata$rows + 33554432
            releaseWorkflowTableReadScope(scope)
            record$page_hash_sha256 <- digest::digest(unname(harness$kitFingerprintTablePages(store, table_reference,
                function(name) get(name, ns))), algo = "sha256")
            record$counts_sha256 <- tryCatch(kitCountsHash(store, table_reference, handoff$result$counts, "Protein.Group",
                resolve_saved = identical(op, "peptide_qvalue_filter")),
                error = function(e) NA_character_)
            record$table_observed <- !is.na(record$page_hash_sha256)
        }
    }
    jsonlite::write_json(record, a[["out"]], auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    cat(sprintf("chain-step %s [%s]: %s, %.1fs, VmHWM above baseline %.3f GiB, worker value max element %s bytes, state %s\n",
        op, launch, status, seconds, record$peak_above_baseline_bytes / GiB,
        format(naOr(record$worker_value_max_element_bytes, NA)), format(record$state_name)))
    if (!is.null(condition)) cat("condition:", condition$class, "|", condition$message, "\n")
    invisible(record)
}

# --- the chain, in the driver --------------------------------------------------------------------------------------
cell <- function(x) if (is.null(x) || !length(x)) NA else x[[1L]]

# Which limit caused a stop (K286-28, K286-41, K286-42): attributed before any constant moves. Classes do not travel from a
# worker, so the N-side and M-side sentences are matched by text as well.
attribute <- function(status, class, message, envelope_text) {
    if (identical(status, "completed")) return("none")
    class <- naOr(class, "")
    message <- naOr(message, "")
    if (isTRUE(envelope_text) || grepl(ENVELOPE_TEXT, message, fixed = TRUE)) return("worker_envelope")
    if (grepl("dia_limit_(peptides|workspace)", class) || grepl("different peptide sequences", message, fixed = TRUE) ||
        grepl("need more memory for the peptide counts", message, fixed = TRUE)) return("peptide")
    if (grepl("dia_limit_(entries|groups|runs|group_entries|annotation_bytes)", class) ||
        grepl("Protein.Ids column|protein groups|more than 10,000 runs|One protein group lists|The protein annotation of this data set",
            message)) return("protein_or_run")
    "unattributed"
}

driverMain <- function() {
    a <- kitArgs()
    route <- a[["route"]]
    launch <- a[["launch"]]
    out_dir <- a[["out"]]
    stopifnot(route %in% c("DIA", "DIA_LIMPA"), launch %in% c("inprocess", "managed"), dir.exists(a[["store"]]))
    work <- if ("work" %in% names(a)) a[["work"]] else file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "kit286-chain")
    plant <- if ("plant" %in% names(a)) a[["plant"]] else "none"
    stop_after <- if ("stop_after" %in% names(a)) a[["stop_after"]] else NULL
    ruv <- if ("ruv" %in% names(a)) a[["ruv"]] else "skip"
    publish_da <- identical(a[["publish_da"]], "1")
    diag <- if ("diag" %in% names(a)) a[["diag"]] else "0"
    copy <- file.path(work, paste0("chain-", route, "-", launch, "-", plant, "-", ruv, publish_da, "-", basename(a[["store"]])))
    dir.create(file.path(out_dir, "steps"), recursive = TRUE)
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    stopifnot(!dir.exists(copy), identical(system2("cp", c("-a", "--reflink=auto", shQuote(a[["store"]]), shQuote(copy))), 0L))
    fasta <- paste0(a[["store"]], ".fasta.RDS")
    fasta_copy <- if (file.exists(fasta)) { file.copy(fasta, paste0(copy, ".fasta.RDS")); paste0(copy, ".fasta.RDS") } else NULL
    rscript <- file.path(R.home("bin"), "Rscript")
    scope <- if (identical(Sys.getenv("KIT286_SCOPE"), "1")) "1" else "0"
    steps <- chainSteps(route, fasta_copy, stop_after, plant, ruv, publish_da)
    rows <- list()
    for (i in seq_along(steps)) {
        step <- steps[[i]]
        id <- sprintf("%s_%s_%02d_%s", route, launch, i, step$operation)
        params <- file.path(work, paste0(basename(copy), "-", i, ".params.rds"))
        saveRDS(step, params)
        json <- file.path(out_dir, "steps", paste0(id, ".json"))
        log <- file.path(out_dir, "steps", paste0(id, ".log"))
        started <- proc.time()[["elapsed"]]
        exit <- system2("bash", c(WRAPPER, rscript, "--vanilla", CHAIN_SCRIPT, "role=step", paste0("op=", step$operation),
            paste0("store=", copy), paste0("params=", params), paste0("out=", json), paste0("launch=", launch),
            paste0("diag=", diag)),
            stdout = log, stderr = log, env = paste0("KIT286_SCOPE=", scope))
        wall <- proc.time()[["elapsed"]] - started
        cat(grep("^(chain-step|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
        m <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
        status <- naOr(cell(m$status), "no_result")
        rows[[i]] <- data.frame(step = i, operation = step$operation, route = route, launch = launch, plant = plant,
            exit = exit, status = status, seconds = cell(m$seconds), wall_seconds = round(wall, 1),
            peak_above_baseline_gib = cell(m$peak_above_baseline_bytes) / GiB,
            cgroup_memory_peak_gib = cell(m$cgroup_memory_peak_bytes) / GiB, cgroup_reason = cell(m$cgroup_reason),
            handoff_file_bytes = cell(m$handoff_file_bytes), worker_value_max_element_bytes = cell(m$worker_value_max_element_bytes),
            worker_value_total_bytes = cell(m$worker_value_bytes$TOTAL), envelope_bound_bytes = KIT286_WORKER_ENVELOPE_BYTES,
            largest_new_entity_bytes = cell(m$largest_new_entity_bytes), store_growth_bytes = cell(m$store_growth_bytes),
            product_bound_bytes = KIT286_PRODUCT_BYTES, accepted_object_bytes = cell(m$accepted_object_bytes),
            rows_out = cell(m$rows_out), group_index_bytes_term = cell(m$group_index_bytes_term),
            counts_sha256 = cell(m$counts_sha256), page_hash_sha256 = cell(m$page_hash_sha256),
            table_observed = cell(m$table_observed), param_error = cell(m$param_error),
            state_name = cell(m$state_name), state_name_expected = cell(m$state_name_expected),
            finish_mock_called = cell(m$finish_mock_called),
            head_unchanged = if (is.na(cell(m$head_before)) || is.na(cell(m$head_after))) NA else
                identical(cell(m$head_before), cell(m$head_after)),
            output_files_new = cell(m$output_files_new), cleanup_applied = cell(m$cleanup_applied),
            expect_table = cell(m$expect_table), expect_counts = cell(m$expect_counts), expect_publish = cell(m$expect_publish),
            # the per-step predictions, judged: FALSE is a failed prediction (a step that completed without what was listed)
            table_ok = !identical(status, "completed") || !isTRUE(cell(m$expect_table)) || isTRUE(cell(m$table_observed)),
            counts_ok = !identical(status, "completed") || !isTRUE(cell(m$expect_counts)) || !is.na(cell(m$counts_sha256)),
            publish_ok = !identical(status, "completed") || !isTRUE(cell(m$expect_publish)) || isTRUE(cell(m$output_files_new) > 0),
            state_ok = !identical(status, "completed") || is.na(cell(m$state_name_expected)) ||
                identical(cell(m$state_name), cell(m$state_name_expected)),
            condition_class = cell(m$condition$class), condition_message = cell(m$condition$message),
            attribution = attribute(status, cell(m$condition$class), cell(m$condition$message),
                cell(m$envelope_text)), stringsAsFactors = FALSE)
        utils::write.table(do.call(rbind, rows), file.path(out_dir, "steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        # A refused or failed step ends the chain: the next step has no accepted input.
        if (!identical(status, "completed")) break
    }
    unlink(copy, recursive = TRUE)
    invisible(rows)
}

role <- kitArgs()[["role"]]
stopifnot(role %in% c("driver", "step"))
main <- if (role == "driver") driverMain else stepMain
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
