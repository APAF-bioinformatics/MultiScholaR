#' Internal session loading handler for Proteomics DA module
#' @keywords internal
da_server_load_session_handler <- function(input, output, session, da_data, workflow_data, experiment_paths) {
  session_chooser <- NULL
  if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
    # KIT-380: the user's home folder leads the places; Browse and the path box set one chosen file.
    shinyFiles::shinyFileChoose(input, "session_archive", roots = chooserDefaultVolumes, session = session,
      filetypes = c("tar", "rds", "RDS"))
    session_chooser <- registerChooserFilePath(input, session, "session_archive", "session_archive_typed",
      chooserDefaultVolumes, c("tar", "rds"))
  }
  upload_arrived <- registerSessionUploadGate(input)
  asked <- asked_name <- NULL # the file the load is reading, and the name it is told by
  # G2-06: with differential results on the page the load is asked about first, as for the other omics.
  # `replace`: the user has answered that differing files may be set aside; `chosen`: the file that question was about,
  # `chosen_name` the name it is told by.
  load_session <- function(replace = FALSE, chosen = NULL, chosen_name = chosen) {
    if (!replace && is.null(session_chooser) && !upload_arrived()) return(invisible(NULL))
    # KIT-380: the box's text is read when the button is clicked; a refused text loads nothing.
    if (!replace && !is.null(session_chooser) && !isTRUE(session_chooser$sync())) return(invisible(NULL))
    withDIAStateScope(getDIAActiveManager(), function() {
    cat("=== LOAD FILTERED SESSION BUTTON CLICKED (DA) ===\n")

    tryCatch(
      {
        # Check for latest session file
        source_dir <- experiment_paths$source_dir
        if (is.null(source_dir) || !dir.exists(source_dir)) {
          stop("Could not find the source directory to load session data.")
        }

        selected_session <- chosen
        selected_name <- chosen_name
        if (!replace && !is.null(session_chooser)) {
          selected_session <- selected_name <- session_chooser$path()
        } else if (!replace && !is.null(input$session_archive_standard$datapath)) {
          selected_session <- input$session_archive_standard$datapath
          # An upload arrives under Shiny's own name ("0.tar"), which has lost ".msdia": the user's file name tells. A
          # second download ("x.msdia (1).tar") and capitals are the same kind of file; its content decides.
          uploaded_name <- input$session_archive_standard$name
          selected_name <- if (checkmate::test_string(uploaded_name, min.chars = 1L)) uploaded_name else selected_session
        }
        asked <<- selected_session
        asked_name <<- selected_name
        native_pointer <- file.path(source_dir, "filtered_session_latest.json")
        native_requested <- !is.null(selected_session) && grepl("[.]msdia[^/\\\\]*[.]tar$", selected_name, ignore.case = TRUE) ||
          is.null(selected_session) && file.exists(native_pointer)
        latest_session_file <- if (!is.null(selected_session)) selected_session else if (native_requested)
          native_pointer else file.path(source_dir, "filtered_session_data_latest.rds")

        if (!file.exists(latest_session_file)) {
          stop("No exported session data found. Please export session data from the Normalisation tab first.")
        }

        shiny::withProgress(message = "Loading filtered session data...", value = 0, {
          # Step 1: Load session data
          shiny::incProgress(0.3, detail = "Reading session file...")
          if (native_requested) {
            # A cut, changed or wrong file is refused in the sentences of the other omics' archives.
            texts <- trxSessionRefusalTexts("proteomics")
            damaged <- function(error) {
              logger::log_error(logger::skip_formatter(paste("The session file was refused:", conditionMessage(error))))
              rlang::abort(texts$damaged, class = "trx_session_refused")
            }
            session_data <- if (is.null(selected_session))
              tryCatch(resolveDIANativeOwnedExport(workflow_data$state_manager, native_pointer),
                saved_entity_corrupt = damaged) else NULL
            own_export <- !is.null(session_data)
            if (is.null(session_data)) {
              archive <- if (is.null(selected_session))
                tryCatch(readDIANativeLatestPath(native_pointer), error = damaged) else selected_session
              imported <- openRefusableSessionArchive(archive, source_dir, texts, function(workflow)
                if (tolower(workflow) %in% omicsWorkflowTypes()) sprintf(texts$other, tolower(workflow)))
              session_data <- adoptDIANativeSession(imported, workflow_data, session, source_dir, experiment_paths, replace)
              if (!is.null(session_data$moved_aside_note)) shiny::showNotification(session_data$moved_aside_note,
                type = "message", duration = NULL)
              # KIT-216 (item 6, T1): an archive whose current state was the enrichment opened at its table.
              if (!is.null(session_data$enrichment_conversion)) shiny::showNotification(session_data$enrichment_conversion,
                type = "message", duration = NULL)
              if (!is.null(session_data$kept_files_note)) shiny::showNotification(session_data$kept_files_note,
                type = "warning", duration = NULL)
            }
            owned_generation <- TRUE
          } else {
            session_data <- resolveDIAOwnedExport(workflow_data$state_manager, latest_session_file)
            own_export <- owned_generation <- !is.null(session_data)
            if (!owned_generation) session_data <- readSavedSessionFile(latest_session_file, paste("This file is not a saved",
              "MultiScholaR session. Choose a file whose name ends in .msdia.tar or .rds."))
          }
          # The window's own export: the comparisons last saved in the window stay in use, not the file's older list.
          kept_comparisons <- FALSE
          if (own_export) {
            saved_since <- shiny::isolate(workflow_data$contrasts_tbl)
            kept_comparisons <- !identical(diaNativeComparisons(saved_since$contrasts),
              diaNativeComparisons(session_data$contrasts_tbl$contrasts))
            if (kept_comparisons) session_data$contrasts_tbl <- saved_since
          }
          validateProtDaFilteredSession(session_data, source_dir = source_dir, manager = workflow_data$state_manager)
          adopted_legacy <- !owned_generation && ingestDIANativeLegacySession(session_data, workflow_data, session,
            source_dir, experiment_paths, replace, own = startsWith(normalizePath(latest_session_file, winslash = "/"),
              paste0(normalizePath(source_dir, winslash = "/"), "/")))
          if (adopted_legacy) {
            if (!is.null(attr(adopted_legacy, "note"))) shiny::showNotification(attr(adopted_legacy, "note"),
              type = "message", duration = NULL)
            owned_generation <- TRUE
            session_data$current_s4_object <- getDIAStateReference(workflow_data$state_manager)
            session_data$correlation_filtered_s4 <- getDIAStateReference(workflow_data$state_manager, "correlation_filtered")
            session_data$r6_complete_states <- NULL
          }

          cat("*** LOAD: Session data loaded successfully ***\n")
          cat(sprintf("*** LOAD: Export timestamp: %s ***\n", session_data$export_timestamp))
          cat(sprintf("*** LOAD: R6 current state: %s ***\n", session_data$r6_current_state_name))
          cat(sprintf("*** LOAD: Protein count: %d ***\n", session_data$final_protein_count))
          cat(sprintf("*** LOAD: Sample count: %d ***\n", session_data$final_sample_count))

          # Step 2: Restore R6 state manager completely
          shiny::incProgress(0.3, detail = "Restoring R6 state...")

          # Restore the complete R6 state structure
          r6_complete_states <- session_data$r6_complete_states
          if (is.null(r6_complete_states)) {
            r6_complete_states <- list()
          }
          if (!is.null(session_data$r6_current_state_name) &&
              !is.null(session_data$current_s4_object) &&
              is.null(r6_complete_states[[session_data$r6_current_state_name]])) {
            r6_complete_states[[session_data$r6_current_state_name]] <- session_data$current_s4_object
          }

          r6_state_history <- session_data$r6_state_history
          if (is.null(r6_state_history)) {
            r6_state_history <- names(r6_complete_states)
          }

          if (owned_generation) {
            cat("*** LOAD DA: Verified owned generation; existing history retained ***\n")
          } else if (inherits(workflow_data$state_manager, "DIAStateAdapter")) {
            restoreDIAStateSession(workflow_data$state_manager, r6_complete_states,
              r6_state_history, session_data$r6_current_state_name)
          } else {
            workflow_data$state_manager$states <- r6_complete_states
            workflow_data$state_manager$state_history <- r6_state_history
            workflow_data$state_manager$current_state <- session_data$r6_current_state_name
          }

          # G1-06: a project of an earlier version whose normalised table was made from an undone table.
          stale <- discardDIAStaleNormalisation(workflow_data$state_manager,
            (if (inherits(workflow_data$state_manager, "DIAStateAdapter"))
              workflow_data$state_manager$.context$native_extra_references$normalization_input_reference) %||%
              session_data$normalization_input_reference)

          cat("*** LOAD DA: R6 state manager completely restored ***\n")
          cat(sprintf("*** LOAD DA: Restored %d states ***\n", if (owned_generation)
            length(workflow_data$state_manager$.context$snapshot$states) else length(r6_complete_states)))
          cat(sprintf("*** LOAD DA: State history: %s ***\n", paste(unlist(r6_state_history), collapse = " -> ")))
          cat(sprintf("*** LOAD DA: Current state set to: %s ***\n", session_data$r6_current_state_name))
          if (inherits(workflow_data$state_manager, "DIAStateAdapter")) {
            r6_complete_states <- NULL
            session_data$r6_complete_states <- NULL
          }

          # Step 3: Restore workflow data
          shiny::incProgress(0.2, detail = "Restoring workflow data...")

          # A session of a design without comparisons holds none: the Design page shows none, and a run asks for one.
          workflow_data$contrasts_tbl <- if (NROW(session_data$contrasts_tbl) > 0L) session_data$contrasts_tbl
          workflow_data$design_matrix <- session_data$design_matrix
          # A session saved without the record leaves none: Undo then does not guess.
          workflow_data$design_renames <- session_data$design_renames
          workflow_data$config_list <- session_data$config_list
          workflow_data$design_session_loaded <- list(at = Sys.time())
          # The counts the report states are the file's own: without this, those of the analysis held before stay (a
          # session archive's are restored as it is adopted).
          if (!native_requested) workflow_data$protein_counts <- session_data$protein_counts
          # An `.rds` records none of these unless it was written to: what it does not hold is as in a new window, never the
          # replaced analysis's (annotation and sequences are read again from the project's own files; a session archive's
          # are restored as it is adopted).
          if (!native_requested && !own_export) {
            for (field in c("organism_name", "taxon_id", "aa_seq_tbl_final", "uniprot_dat_cln", "column_mapping",
                "ruv_control_list", "da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")) {
              workflow_data[[field]] <- session_data[[field]]
            }
            # The project's own files fill what an `.rds` does not hold, only where the session is this project's.
            belongs <- adopted_legacy || isTRUE(tryCatch(assertDIASessionDesignCurrent(list(
              design_matrix = session_data$design_matrix, project_inputs = session_data$project_inputs), source_dir),
              error = function(e) FALSE))
            fasta_table <- file.path(source_dir, "aa_seq_tbl_final.RDS")
            if (belongs && is.null(session_data$aa_seq_tbl_final) && file.exists(fasta_table)) {
              workflow_data$aa_seq_tbl_final <- tryCatch(readRDS(fasta_table), error = function(e) {
                logger::log_warn(paste("Could not read aa_seq_tbl_final.RDS:", conditionMessage(e)))
                NULL
              })
            }
            if (belongs && !length(session_data$ruv_control_list)) {
              workflow_data$ruv_control_list <- tryCatch(readOmicsDesignControlList(source_dir), error = function(e) {
                shiny::showNotification(paste("The RUV control list in the project folder (ruv_control_list.txt) could",
                  "not be read, so it was not loaded."), type = "warning", duration = NULL)
                NULL
              })
            }
            unrecorded <- c("the organism", "the column mapping", "a RUV control list")[c(
              !length(session_data$organism_name), !length(session_data$column_mapping),
              !length(shiny::isolate(workflow_data$ruv_control_list)))]
            if (length(unrecorded)) {
              shiny::showNotification(sprintf("Not recorded in this session: %s. Set them again where a step needs them.",
                paste(unrecorded, collapse = ", ")), type = "message", duration = 15)
            }
          }
          # What study_parameters.txt states of the analysis: assigned also when the session holds none, so that the
          # replaced analysis's clean-up, RUV, QC, FASTA and species settings do not stay.
          for (field in c("fasta_metadata", "accession_cleanup_results", "ruv_optimization_result", "qc_params",
              "mixed_species_analysis")) {
            workflow_data[[field]] <- session_data[[field]]
          }
          # The session's design and data are what a later design save is compared with: without this, data imported
          # after the load would be compared with itself. A file without its data counts any import as new.
          session_table <- session_data$data_cln
          if (is.null(session_table) && !grepl("[.]rds$", latest_session_file, ignore.case = TRUE)) {
            session_table <- shiny::isolate(workflow_data$data_cln)
          }
          rememberOmicsDesignCommit(workflow_data$state_manager, session_data$design_matrix, session_table,
            controlList = shiny::isolate(workflow_data$ruv_control_list))
          sayOmicsSessionDesignBehind(workflow_data, session_data, source_dir)

          # Step 4: Update DA module state
          shiny::incProgress(0.15, detail = "Updating the differential abundance page...")

          da_data$current_s4_object <- session_data$current_s4_object

          # Set contrasts available from loaded session; without any, the pairs are worked out as after a design save
          if (NROW(session_data$contrasts_tbl) == 0L) {
            da_data$contrasts_available <- NULL
          } else {
            if ("contrasts" %in% names(session_data$contrasts_tbl)) {
              da_data$contrasts_available <- session_data$contrasts_tbl$contrasts
            } else {
              da_data$contrasts_available <- session_data$contrasts_tbl[, 1]
            }
          }

          # Formula access is metadata-only for native component sessions.
          loaded_args <- if (isSavedWorkflowReference(session_data$current_s4_object))
            readDIAStateMetadata(workflow_data$state_manager, session_data$current_s4_object)$data$slots$args else
            session_data$current_s4_object@args
          object_formula <- loaded_args$daAnalysisUI$formula_string %||% loaded_args$deAnalysisParameters$formula_string
          reopened <- reopenedProtDaFormula(session_data, loaded_args, source_dir)
          saved_formula <- reopened$session
          if (!is.null(saved_formula)) {
              use_formula <- function(formula_from_s4) {
                workflow_data$config_list <- setOmicsDesignFormula(shiny::isolate(workflow_data$config_list), formula_from_s4)
                da_data$formula_from_s4 <- formula_from_s4

                # Update UI with formula from S4
                shiny::updateTextAreaInput(
                  session,
                  "formula_string",
                  value = formula_from_s4
                )
                da_data$session_filled$formula_string <- formula_from_s4
                note <- omicsDaFormulaRestoreNote(formula_from_s4, saved_formula, object_formula, source_dir,
                  session_data$export_timestamp)
                if (!is.null(note)) shiny::showNotification(note, type = "message", duration = 15)
              }
              if (is.null(reopened$choice)) {
                use_formula(reopened$formula)
              } else {
                askOmicsDaFormula(input, session, reopened$choice, function(formula) {
                  use_formula(formula)
                  writeOmicsDaFormulaIni(source_dir, shiny::isolate(workflow_data$config_list))
                })
              }
          }

          # [OK] NEW: Load UniProt annotations if available
          shiny::incProgress(0.05, detail = "Loading UniProt annotations...")

          cat("*** LOAD: Checking for UniProt annotations ***\n")
          tryCatch(
            {
              # Try to load uniprot_dat_cln.RDS from scripts directory
              scripts_uniprot_path <- file.path(source_dir, "uniprot_dat_cln.RDS")

              if (native_requested && is.data.frame(session_data$uniprot_dat_cln)) {
                workflow_data$uniprot_dat_cln <- session_data$uniprot_dat_cln
              } else if (file.exists(scripts_uniprot_path)) {
                cat(sprintf("*** LOAD: Found uniprot_dat_cln.RDS at %s ***\n", scripts_uniprot_path))

                uniprot_dat_cln <- readRDS(scripts_uniprot_path)

                # Store on the workflow bus (the owned payload the DA and enrichment steps read)
                workflow_data$uniprot_dat_cln <- uniprot_dat_cln

                cat(sprintf("*** LOAD: Successfully loaded %d UniProt annotations ***\n", nrow(uniprot_dat_cln)))
                logger::log_info(paste("Loaded UniProt annotations from", scripts_uniprot_path))

                # Show notification to user
                shiny::showNotification(
                  sprintf(if (is.data.frame(shiny::isolate(workflow_data$aa_seq_tbl_final)))
                    "Protein annotations loaded for %d proteins (UniProt, and FASTA gene names where UniProt gave none)." else
                    "Protein annotations loaded for %d proteins (UniProt).", nrow(uniprot_dat_cln)),
                  type = "message",
                  duration = 5
                )
              } else {
                cat(sprintf("*** LOAD: No uniprot_dat_cln.RDS found at %s ***\n", scripts_uniprot_path))
                logger::log_info("No UniProt annotations file found - enrichment analysis may have limited functionality")

                fasta_names <- !is.null(protDaDisplayAnnotations(NULL,
                  list(aa_seq_tbl_final = shiny::isolate(workflow_data$aa_seq_tbl_final))))
                shiny::showNotification(
                  if (is.null(shiny::isolate(workflow_data$uniprot_dat_cln)) && fasta_names)
                    paste("This session holds no UniProt annotation and the project folder has none: gene names come from",
                      "the FASTA file, and enrichment analysis is limited.") else
                  if (is.null(shiny::isolate(workflow_data$uniprot_dat_cln)))
                    paste("This session holds no protein annotation and the project folder has none, so gene names are not",
                      "shown and enrichment analysis is limited.") else
                    "No UniProt annotations found in session. Enrichment analysis may be limited.",
                  type = "warning",
                  duration = 10
                )
              }
            },
            error = function(e) {
              cat(sprintf("*** LOAD: Error loading UniProt annotations: %s ***\n", e$message))
              logger::log_warn(paste("Error loading UniProt annotations:", e$message))

              shiny::showNotification(
                paste("Warning: Could not load UniProt annotations:", e$message),
                type = "warning",
                duration = 8
              )
            }
          )

          # [OK] NEW: Restore FASTA metadata for complete audit trail
          cat("*** LOAD: Restoring FASTA metadata ***\n")
          if (!is.null(session_data$fasta_metadata)) {
            cat(sprintf(
              "*** LOAD: FASTA metadata restored (format: %s, sequences: %d) ***\n",
              session_data$fasta_metadata$fasta_format,
              session_data$fasta_metadata$num_sequences
            ))
          } else {
            cat("*** LOAD: No FASTA metadata in session data ***\n")
          }

          # [OK] NEW: Restore accession cleanup results
          cat("*** LOAD: Restoring accession cleanup results ***\n")
          if (!is.null(session_data$accession_cleanup_results)) {
            cat(sprintf(
              "*** LOAD: Accession cleanup results restored (applied: %s, method: %s) ***\n",
              session_data$accession_cleanup_results$cleanup_applied,
              session_data$accession_cleanup_results$aggregation_method
            ))
          } else {
            cat("*** LOAD: No accession cleanup results in session data ***\n")
          }

          # [OK] NEW: Restore complete RUV optimization results
          cat("*** LOAD: Restoring complete RUV optimization results ***\n")
          if (!is.null(session_data$ruv_optimization_result)) {
            cat(sprintf(
              "*** LOAD: RUV optimization results restored (k: %d, percentage: %.1f%%) ***\n",
              session_data$ruv_optimization_result$best_k,
              session_data$ruv_optimization_result$best_percentage
            ))
          } else {
            cat("*** LOAD: No complete RUV optimization results in session data ***\n")
          }

          # [OK] NEW: Restore QC parameters
          cat("*** LOAD: Restoring QC parameters ***\n")
          if (!is.null(session_data$qc_params)) {
            param_count <- length(unlist(session_data$qc_params, recursive = FALSE))
            cat(sprintf("*** LOAD: QC parameters restored (%d parameter groups) ***\n", param_count))
          } else {
            cat("*** LOAD: No QC parameters in session data ***\n")
          }

          # [OK] NEW: Restore mixed species FASTA analysis metadata for enrichment filtering
          cat("*** LOAD: Restoring mixed species analysis metadata ***\n")
          # VAL-1263: an existing project keeps its organism number (the enrichment box has no filled-in default).
          savedTaxon <- session_data$taxon_id %||% session_data$mixed_species_analysis$selected_taxon_id
          if (protOrganismTaxonUnset(shiny::isolate(workflow_data$taxon_id)) && !protOrganismTaxonUnset(savedTaxon)) {
            workflow_data$taxon_id <- as.numeric(savedTaxon)
          }
          if (!is.null(session_data$mixed_species_analysis)) {
            if (isTRUE(session_data$mixed_species_analysis$enabled)) {
              cat(sprintf(
                "*** LOAD: Mixed species analysis restored (enabled: TRUE, organism: %s, taxon: %s) ***\n",
                session_data$mixed_species_analysis$selected_organism,
                session_data$mixed_species_analysis$selected_taxon_id
              ))

              shiny::showNotification(
                sprintf(
                  "Mixed species FASTA detected: %s. Enrichment filtering will be auto-enabled.",
                  session_data$mixed_species_analysis$selected_organism
                ),
                type = "message",
                duration = 5
              )
            } else {
              cat("*** LOAD: Mixed species analysis restored (enabled: FALSE) ***\n")
            }
          } else {
            cat("*** LOAD: No mixed species analysis metadata in session data ***\n")
          }

          # A failed RUV-III request belongs to the analysis that is open. A session that replaces it ends the request; the
          # window's own export is that analysis, so there it stands.
          if (!own_export && protNormRuvFailed(workflow_data)) workflow_data$ruv_run_failed <- FALSE

          # Update tab status - must replace entire list to trigger reactivity
          # KIT-306 (AUDIT-KIT-306 F04 a): while a failed RUV covariates request stands the statuses stay as it left them.
          if (!protNormRuvFailed(workflow_data)) {
            updated_status <- workflow_data$tab_status
            # G1-35 (8): the step bar ticks every step the session holds.
            updated_status$setup_import <- updated_status$design_matrix <- updated_status$quality_control <- "complete"
            updated_status$normalization <- if (is.null(stale)) "complete" else "pending"
            updated_status$differential_expression <- "pending"
            workflow_data$tab_status <- updated_status
          }
          # A load of this window's own export adopts nothing: the Summary and Enrichment pages are told here.
          workflow_data$session_reloaded <- Sys.time()
          dropOmicsOtherFolderNotice()

          # Trigger state update for other modules
          manager <- workflow_data$state_manager
          # KIT-177 outcome 4: a label-free or TMT design state saved by an earlier version (log2(x + 1)), told once.
          notifyProtDesignEarlierTransform(manager)
          limits_set <- FALSE
          if (!is.null(manager$.context$snapshot$da_results)) {
            results <- resolveDIAStateValue(manager$.context, manager$.context$snapshot$da_results)
            if (!isDIAResultManifest(results)) stop("The differential results in this session file are not complete. Choose another saved session file.")
            current_components <- readDIAStateMetadata(manager)$data$components
            tested_components <- readDIAStateMetadata(manager, results$source)$data$components
            matching <- identical(current_components[c("protein_quant_table", "design_matrix", "protein_id_table")],
              tested_components[c("protein_quant_table", "design_matrix", "protein_id_table")])
            # Old results are shown only beside what they were fitted with, and only while the project's result files
            # are theirs.
            if (matching && !isTRUE(manager$.context$session_results_differ) &&
                diaSessionResultsBelong(results, session_data, reopened$formula,
                  # the fitted table's row order decides each pair's direction, as on this page
                  readDIAExecutionComponents(manager, results$source, fields = "design_matrix")@design_matrix)) {
            da_data$da_results_list <- results
            da_data$analysis_complete <- TRUE
            workflow_data$da_analysis_results_list <- results
            choices <- stats::setNames(results$contrasts$friendly_names, results$contrasts$friendly_names)
            for (name in c("volcano_contrast", "heatmap_contrast", "table_contrast"))
              shiny::updateSelectInput(session, name, choices = choices)
            shiny::updateTextAreaInput(session, "formula_string", value = results$parameters$formula)
            shiny::updateNumericInput(session, "da_q_val_thresh", value = results$parameters$qvalue)
            shiny::updateSelectInput(session, "da_significance_method", selected = daResultsSignificanceMethod(results))
            shiny::updateNumericInput(session, "treat_lfc_cutoff", value = results$parameters$lfc)
            limits_set <- TRUE
            da_data$session_filled <- list(formula_string = results$parameters$formula,
              da_q_val_thresh = results$parameters$qvalue,
              da_significance_method = daResultsSignificanceMethod(results), treat_lfc_cutoff = results$parameters$lfc)
            } else {
              dropDIAStoredDaResults(manager)
              da_data$da_results_list <- NULL
              da_data$analysis_complete <- FALSE
              workflow_data$da_analysis_results_list <- NULL
              shiny::showNotification(diaSessionResultsNotShownText(manager$.context$session_without_record),
                type = "warning", duration = NULL)
            }
          } else {
            # a session saved before any analysis: results already on the page are not this session's
            da_data$da_results_list <- NULL
            da_data$analysis_complete <- FALSE
            workflow_data$da_analysis_results_list <- NULL
            if (isTRUE(manager$.context$session_results_differ) || (!is.null(experiment_paths$da_output_dir) &&
                length(list.files(experiment_paths$da_output_dir, recursive = TRUE)))) {
              shiny::showNotification(diaSessionResultsNotShownText(manager$.context$session_without_record),
                type = "warning", duration = NULL)
            }
          }
          # The results' own limits are on the page; else those the file records, else the page's defaults and one line.
          if (!limits_set && !own_export) {
            da_data$session_filled <- omicsDaApplyLoadedLimits(input, session, shiny::isolate(da_data$session_filled),
              omicsDaSessionLimits(session_data, loaded_args), omicsDaRecordLimits(source_dir),
              formula = if (is.null(loaded_args$daAnalysisUI$formula_string %||% session_data$da_ui_params$formula_string))
                list(shown = if (is.null(reopened$choice)) reopened$formula))
          }
          # G2-06: a session that holds no differential results leaves none of the replaced analysis's on the page.
          if (is.null(manager$.context$snapshot$da_results)) {
            da_data$da_results_list <- NULL
            da_data$analysis_complete <- FALSE
            workflow_data$da_analysis_results_list <- NULL
          }
          if (!is.null(stale)) {
            da_data$da_results_list <- NULL
            workflow_data$da_analysis_results_list <- NULL
            integration <- experiment_paths$integration_dir %||%
              if (!is.null(experiment_paths$base_dir)) file.path(experiment_paths$base_dir, "integration")
            input <- tryCatch(removeOmicIntegrationInput(integration, "proteomics"), error = function(e) {
              shiny::showNotification(cli::ansi_strip(conditionMessage(e)), type = "warning", duration = NULL)
              NULL
            })
            aside <- attr(input, "set_aside")
            if (length(aside)) shiny::showNotification(workflowSummaryOlderInputText(aside, TRUE), type = "warning",
              duration = NULL)
            da_data$current_s4_object <- NULL
            da_data$analysis_complete <- FALSE
          }
          # A session of an earlier version: what could not be checked, and a design brought to the session's (lasting).
          for (notice in manager$.context$session_notices) {
            shiny::showNotification(notice, type = "warning", duration = NULL)
          }
          # Results that belong to the loaded table (the checks above) are the finished step: Summary and report opens,
          # and no new run is asked for.
          # One condition for the step and for the load message.
          ruv_failed <- shiny::isolate(protNormRuvFailed(workflow_data))
          step_done <- isTRUE(shiny::isolate(da_data$analysis_complete)) && !ruv_failed &&
              !"differential" %in% shiny::isolate(omicOutdated(workflow_data))
          if (step_done) {
            done_status <- shiny::isolate(workflow_data$tab_status)
            done_status$differential_expression <- done_status$differential_abundance <- "complete"
            if (identical(done_status$enrichment_analysis %||% "disabled", "disabled")) {
              done_status$enrichment_analysis <- "pending"
            }
            workflow_data$tab_status <- done_status
            omicResultsChanged(workflow_data)
          }
          # Told once: loading this window's own export later is not that older file.
          context <- manager$.context
          if (is.environment(context)) context$session_notices <- NULL
          # The state update below refills the box with the loaded configuration's formula.
          session$userData[[session$ns("daFormulaRefill")]] <- NULL
          setDaRunState(da_data, "refusal", NULL)
          clearDaUnsaved(da_data)
          omicDaForgetNotTested(session)
          workflow_data$state_update_trigger <- Sys.time()
        })

        if (!is.null(stale)) {
          logger::log_warn(stale)
          shiny::showNotification(stale, type = "warning", duration = NULL)
          return(invisible(NULL))
        }

        # Create summary message
        shown <- isTRUE(shiny::isolate(da_data$analysis_complete))
        next_press <- protDaLoadedNextText(shown, step_done, ruv_failed,
          identical(workflowDaResultStatus(manager), "stale"), none = !NROW(session_data$contrasts_tbl))
        summary_msg <- sprintf(
          "Session of %s loaded.\n\nData Summary:\n- Proteins: %d\n- Samples: %d\n- Contrasts: %d\n- State: %s\n- Export time: %s\n\n%s",
          format(session_data$export_timestamp, "%Y-%m-%d %H:%M"),
          session_data$final_protein_count,
          session_data$final_sample_count,
          ifelse(is.null(session_data$contrasts_tbl), 0, nrow(session_data$contrasts_tbl)),
          session_data$r6_current_state_name,
          format(session_data$export_timestamp, "%Y-%m-%d %H:%M:%S"),
          next_press
        )
        if (kept_comparisons) summary_msg <- paste(summary_msg, if (NROW(session_data$contrasts_tbl))
          "The comparisons saved since the export are kept." else
          "No comparison has been saved since the export.", sep = "\n\n")

        markSessionExported(workflow_data) # the loaded work is the file's
        showOmicSessionLoadedNotice(session, summary_msg, 10)

        cat("=== LOAD FILTERED SESSION COMPLETED SUCCESSFULLY ===\n")
      },
      prot_session_confirm = function(condition) {
        file <- asked
        name <- asked_name
        message <- conditionMessage(condition)
        unsaved <- daSessionUnsavedText(session, "proteomics")
        if (!is.null(unsaved)) message <- sub("Load it[?]$", paste(unsaved, "Load it?"), message)
        askOmicDaSessionReplace(session, message, function() load_session(TRUE, file, name))
      },
      error = function(e) {
        # CRITICAL FIX: Use paste() for logger calls in error handlers to avoid interpolation bug
        error_msg <- paste("Error loading session:", e$message)
        cat(paste("***", error_msg, "\n"))
        logger::log_error(error_msg)

        shiny::showNotification(
          if (inherits(e, "trx_session_refused")) conditionMessage(e) else
            if (isOmicsSessionWriteFailure(e)) trxSessionRefusalTexts("proteomics")$write else
              paste("The saved session could not be loaded.", e$message),
          type = "error",
          duration = 10
        )
      }
    )
    })
  }
  # The file the load would read: the chosen one, else the project's latest export.
  chosen_file <- function() {
    selected <- if (!is.null(session_chooser)) session_chooser$path() else input$session_archive_standard$datapath
    if (!is.null(selected)) return(selected)
    pointer <- file.path(experiment_paths$source_dir, "filtered_session_latest.json")
    if (file.exists(pointer)) pointer else file.path(experiment_paths$source_dir, "filtered_session_data_latest.rds")
  }
  shiny::observeEvent(input$load_filtered_session, {
    if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
    if (!is.null(session_chooser) && !isTRUE(session_chooser$sync())) return(invisible(NULL))
    if (is.null(session_chooser) && !upload_arrived()) return(invisible(NULL))
    source_dir <- experiment_paths$source_dir
    # Nothing to load: the load says so and nothing is asked about replacing.
    if (length(source_dir) && !isTRUE(file.exists(chosen_file()))) return(load_session())
    origin <- if (length(source_dir)) sessionOriginQuestion(chosen_file(), sessionProjectName(source_dir), source_dir)
    results <- !is.null(da_data$da_results_list)
    # The window's own latest export keeps the entries of this window, so only its results are asked about.
    replaces <- results || !protDaSessionIsOwnLatest(workflow_data$state_manager, chosen_file(), source_dir) &&
      daSessionWindowHoldsWork(session, workflow_data, NULL, "proteomics")
    if (!replaces && is.null(origin)) return(load_session())
    shiny::showModal(daSessionReplaceModal(session$ns, paste(c(origin, if (replaces) paste(
      "Loading the saved data replaces the analysis that is open.", if (results) paste(
      "Differential results that the saved data does not hold are cleared from this page; the files already saved in the",
      "project folder stay.") else "The files already saved in the project folder stay."),
      if (!protDaSessionIsOwnLatest(workflow_data$state_manager, chosen_file(), source_dir))
        daSessionUnsavedText(session, "proteomics"), "Load it?"), collapse = " ")))
  })
  shiny::observeEvent(input$confirm_load_session, {
    shiny::removeModal()
    if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
    load_session()
  })
}

#' Whether the chosen file (none: the project's latest session) is the session this window last exported, with its
#' analysis not moved on since: loading it keeps the window's own entries.
#' @noRd
protDaSessionIsOwnLatest <- function(manager, path, source_dir) {
  if (!inherits(manager, "DIAStateAdapter") || !length(source_dir)) return(FALSE)
  tryCatch({
    context <- manager$.context
    owned <- context$owned_export
    if (is.null(owned) || !identical(owned$generation, context$head$entity_id)) return(FALSE)
    file <- if (is.null(path) || identical(basename(path), "filtered_session_latest.json"))
      readDIANativeLatestPath(file.path(source_dir, "filtered_session_latest.json")) else path
    normalizePath(file, mustWork = FALSE) %in%
      normalizePath(as.character(c(owned$archive_path, owned$path)), mustWork = FALSE)
  }, error = function(e) FALSE)
}

#' What the load message says last: the next step, on the same condition that marks the differential step done.
#' @param shown The session's differential results are on the page.
#' @param done The differential step is marked done.
#' @param ruvFailed A RUV-III request of this window failed and stands.
#' @noRd
protDaLoadedNextText <- function(shown, done, ruvFailed, outdated = FALSE, none = FALSE) {
  # with no comparison saved the run is refused: the next thing is to save one
  if (none && !done && !ruvFailed) {
    was <- if (outdated) {
      paste0("Its differential abundance results are out of date: ", omicDaOutdatedReason(), ".")
    } else if (shown) "Its differential abundance results are shown."
    return(paste(c(was, paste("Next:", protDaNoComparisonText())), collapse = " "))
  }
  if (outdated && !ruvFailed) {
    return(paste0("Its differential abundance results are out of date: ", omicDaOutdatedReason(),
      ". Next: press 'Run differential abundance' again."))
  }
  if (done) return("Its differential abundance results are shown. Next: open 'Summary and report'.")
  paste(c(if (shown) "Its differential abundance results are shown.",
    if (ruvFailed) protNormRuvFailedTexts()$da else "Next: press 'Run differential abundance'."), collapse = " ")
}
