# KIT-322 (VAL-697 to VAL-700): a supplied RUV control list written in the import spelling is carried through the protein
# accession clean-up before it is matched. How each test fails on the base is stated per test (by expectation, not by an
# error that stops the file), except the guards (G), which pass on both builds. The fixture is synthetic
# (helper-kit322.R); nothing here reads real data.

kit322Ids <- function(object) as.character(object@protein_quant_table[[object@protein_id_column]])

# ---- U: the classification on a hand-made map (no chain) -------------------------------------------------------------------

kit322Map <- function() c(
    "P11111;P22222;P33333" = "P11111", "P44444-2" = "P44444", "P55555" = "P55555", "P66666;P77777" = "P77777",
    "P77777;P88888" = "P77777", "P13131;P24242" = "P24242", "P24242;P35353" = "P24242", "P10101" = "P10101",
    "P10101;P20202" = "P10101", "REV__P99999;CON__Q00001" = NA_character_, "P12121;P34343" = "P12121", "P1;P2" = "P1",
    "P2;P1" = "P1", "Q10001" = "Q10001")
kit322Present <- function() c("P11111", "P44444", "P55555", "P77777", "P24242", "P10101", NA, "P1", "Q10001")
kit322Args <- function() list(protein_accession_key_map = kit322Map(), protein_accession_key_delim = ";")
kit322Translate <- function(listed) ruvTranslateControlList(listed, kit322Present(), kit322Args())

test_that("(KIT-322 U1) the T1 list: the matched entries, the six others by reason, 7 control rows, 2 merged rows left out, 1 of them a control before", {
    listed <- c(kit322Listed()[1:11], "Q10001")
    out <- kit322Translate(listed)
    expect_true(out$in_force)
    expect_identical(unname(out$status), c("translated", "translated", "direct", "translated", "translated",
        "merged_not_all_listed", "merged_not_all_listed", "dropped_by_cleanup", "removed_by_a_step", "in_a_group_only",
        "not_in_table", "direct"))
    expect_identical(sum(out$found), 6L)
    expect_identical(sum(out$rows), 5L)
    expect_identical(kit322Present()[out$rows], c("P11111", "P44444", "P55555", "P77777", "Q10001"))
    expect_setequal(out$left_out, c("P24242", "P10101"))
    expect_identical(out$left_out_were_controls, "P10101")
    fields <- ruvTranslationRecordFields(out)
    expect_identical(fields$ruv_control_list_translated, 4L)
    expect_identical(unlist(fields$ruv_control_list_not_found_reasons), c(removed_by_a_step = 1L, in_a_group_only = 1L,
        merged_not_all_listed = 2L, dropped_by_cleanup = 1L, not_in_table = 1L))
    expect_identical(fields$ruv_control_rows_left_out_merged, 2L)
    expect_identical(fields$ruv_control_rows_left_out_were_controls, 1L)
})

test_that("(KIT-322 U2, G) entries in the cleaned spelling of a row nothing was merged into behave as today; no map is today's result", {
    listed <- c("P55555", "P44444", "Q10001", "P00000")
    out <- kit322Translate(listed)
    expect_identical(unname(out$status), c("direct", "direct", "direct", "not_in_table"))
    expect_identical(ruvTranslationRecordFields(out)$ruv_control_list_translated, 0L)
    plain <- ruvTranslateControlList(listed, kit322Present(), list())
    expect_false(plain$in_force)
    expect_identical(plain$rows, kit322Present() %in% listed)
    expect_identical(plain$found, listed %in% kit322Present())
    expect_null(plain$status)
})

test_that("(KIT-322 U3, T4a to T4c) a merged row is a control only if every contributing group is listed, for every listed entry", {
    full <- kit322Translate(c("P66666;P77777", "P77777;P88888", "Q10001"))
    expect_identical(sum(full$rows), 2L)
    expect_identical(sum(full$found), 3L)
    partly <- kit322Translate(c("P13131;P24242", "Q10001"))
    expect_identical(unname(partly$status), c("merged_not_all_listed", "direct"))
    expect_false("P24242" %in% kit322Present()[partly$rows])
    expect_identical(partly$left_out, "P24242")
    flipped <- kit322Translate(c("P13131;P24242", "P24242;P35353", "Q10001"))
    expect_true("P24242" %in% kit322Present()[flipped$rows])
    # T4c: the entry equal to the row's accession; flipped by listing the other group as well (VAL-700 R3)
    alone <- kit322Translate(c("P10101", "Q10001"))
    expect_identical(unname(alone$status), c("merged_not_all_listed", "direct"))
    expect_identical(alone$left_out_were_controls, "P10101")
    both <- kit322Translate(c("P10101", "P10101;P20202", "Q10001"))
    expect_true("P10101" %in% kit322Present()[both$rows])
    expect_identical(unname(both$status), c("direct", "translated", "direct"))
    expect_length(both$left_out, 0L)
})

test_that("(KIT-322 U4, T5) a whole group in another order resolves only on exact strings and a unique set; a member is only in a group", {
    reordered <- kit322Translate("P22222;P33333;P11111")
    expect_identical(unname(reordered$status), "translated")
    expect_identical(kit322Present()[reordered$rows], "P11111")
    # no isoform stripping in the group comparison: a different set of accessions is a member only
    isoform <- kit322Translate("P11111-2;P22222;P33333")
    expect_identical(unname(isoform$status), "in_a_group_only")
    # two originals with the same set: not unique, so the reordered entry is a member only
    ambiguous <- kit322Translate("P2;P1;")
    expect_identical(unname(ambiguous$status), "in_a_group_only")
    # the exact strings of both originals are those originals (one alone leaves the merged row incomplete)
    expect_identical(unname(kit322Translate(c("P2;P1", "P1;P2"))$status), c("translated", "translated"))
    expect_identical(unname(kit322Translate("P2;P1")$status), "merged_not_all_listed")
    # a chosen accession a step removed, a decoy group, an absent id
    expect_identical(unname(kit322Translate("P12121")$status), "removed_by_a_step")
    expect_identical(unname(kit322Translate("REV__P99999;CON__Q00001")$status), "dropped_by_cleanup")
    expect_identical(unname(kit322Translate("P00000")$status), "not_in_table")
})

# ---- C: the chain through the registered steps -----------------------------------------------------------------------------

test_that("(KIT-322 T1, T6, T8, T13) the chain: found 8, the reasons, the map at the RUV step, identity, the controls leave the DA table", {
    skip_if_not_installed("sva")
    listed <- kit322Listed()
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed, ruv = TRUE)
    result <- out$run$value$ruv_result
    # T1: found 8 (5 on the base)
    expect_identical(result$ruv_control_list_count, 14L)
    expect_identical(length(result$ruv_control_list_unmatched), 6L)
    expect_setequal(result$ruv_control_list_unmatched, c("P13131;P24242", "P10101", "REV__P99999;CON__Q00001", "P12121;P34343",
        "P22222", "P00000"))
    expect_identical(result$ruv_control_list_translated, 4L)
    expect_identical(unlist(result$ruv_control_list_not_found_reasons), c(removed_by_a_step = 1L, in_a_group_only = 1L,
        merged_not_all_listed = 2L, dropped_by_cleanup = 1L, not_in_table = 1L))
    expect_identical(result$ruv_control_rows_left_out_merged, 2L)
    expect_identical(result$ruv_control_rows_left_out_were_controls, 1L)
    expect_identical(out$run$value$ruv_model$control_count, 7L)
    # T6: the map was written by the clean-up and reached the RUV step through the state's record
    expect_type(out$states$cleaned@args$protein_accession_key_map, "character")
    expect_identical(out$states$replicate@args$protein_accession_key_map, out$states$cleaned@args$protein_accession_key_map)
    expect_identical(out$states$replicate@args$protein_accession_key_delim, ";")
    expect_identical(out$states$cleaned@args$protein_accession_key_map[["P44444-2"]], "P44444")
    expect_true(is.na(out$states$cleaned@args$protein_accession_key_map[["REV__P99999;CON__Q00001"]]))
    # T8: the identity is the listed list's
    expect_identical(out$run$value$parameters$ruv_control_list_sha256 %||% result$ruv_control_list_sha256, trxControlListSha256(listed))
    expect_no_error(assertRuvProtectedListMatches(out$states$replicate@args[[QC_PROTECTED_ARGS_KEY]], listed))
    # T13: the control rows (table spelling) leave the final table and the matrix the DA tests
    controls <- c("P11111", "P44444", "P55555", "P77777", "Q10001", "Q10002", "Q10003")
    expect_identical(out$run$value$ruv_controls_removed, sort(controls, method = "radix"))
    expect_identical(out$run$value$ruv_controls_removed_sha256, trxControlListSha256(controls))
    expect_false(any(controls %in% kit322Ids(out$final)))
    expect_false(any(controls %in% rownames(out$final@args$ruv_uncorrected_quant)))
    expect_true(all(c("P10101", "P24242", "Q10004") %in% kit322Ids(out$final)))
})

test_that("(KIT-322 T3) a listed group that fails the quality filters is kept by exemption in the chosen accession's spelling", {
    keys <- c(kit322Keys(), "P51515;P52525")
    object <- kit322Object(keys, sparse = "P51515;P52525")
    out <- kit322Chain(object, kit322Fasta(), listed = "P51515;P52525")
    expect_true("P51515" %in% kit322Ids(out$states$replicate))
    expect_identical(qcKeptByExemptionIds(out$states$replicate@args), "P51515")
    # the base protects nothing: the sparse row fails the strict filter
    unlisted <- kit322Chain(object, kit322Fasta(), listed = NULL)
    expect_false("P51515" %in% kit322Ids(unlisted$states$replicate))
})

test_that("(KIT-322 T9) the diagnostics match the control rows and keep the listed list's count and identity", {
    listed <- kit322Listed()
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed)
    inputs <- ruvDiagnosticsObjectInputs(out$states$replicate)
    reference <- getDIAStateReference(out$manager)
    rows <- kit322Quiet(withDIAStateScope(out$manager, function() diaRuvDiagnosticsMatchIds(out$manager, reference, inputs, listed)))
    expect_setequal(rows, c("P11111", "P44444", "P55555", "P77777", "Q10001", "Q10002", "Q10003"))
    product <- kit322Quiet(buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = listed, match_ids = rows))
    d5 <- product$assays$proteins$d5
    expect_identical(d5$listed, 14L)
    expect_identical(d5$found, 7L)
    expect_identical(product$control_list, list(listed = 14L, sha256 = trxControlListSha256(listed)))
    expect_identical(buildRuvDiagnosticsProduct("before", "cheap", inputs)$assays$proteins$d5, list(status = "no_list"))
})

test_that("(KIT-322 T10) the four new texts carry the counts, no verdict word, and the panel reads the new fields", {
    texts <- omicGuiRuvTexts("proteins")
    keys <- c("result_list_translated", "result_list_not_found", "result_list_controls", "result_list_merged")
    expect_true(all(keys %in% names(texts)))
    verdicts <- c("recommend", "should", "must", "best", "choose", "better", "worse", "smaller", "larger", "follows", "with care")
    for (word in verdicts) expect_false(any(grepl(word, texts[keys], ignore.case = TRUE)), info = word)
    expect_identical(lengths(regmatches(texts[["result_list_not_found"]], gregexpr("%d", texts[["result_list_not_found"]]))), 6L)
    record <- list(ruv_control_list_count = 14L, ruv_control_list_unmatched = letters[1:6], ruv_control_list_translated = 4L,
        ruv_control_list_not_found_reasons = list(removed_by_a_step = 1L, in_a_group_only = 1L, merged_not_all_listed = 2L,
            dropped_by_cleanup = 1L, not_in_table = 1L), ruv_control_rows_left_out_merged = 2L)
    list_info <- omicNormRuvControlList(record)
    expect_identical(list_info$translated, 4L)
    expect_identical(unname(list_info$reasons), c(1L, 1L, 2L, 1L, 1L))
    expect_identical(list_info$left_out, 2L)
    lines <- omicNormRuvTranslationText(list_info, texts, list(all = list(control_count = 7L)))
    expect_length(lines, 4L)
    expect_match(lines[[1L]], "^4 of them were listed as protein groups")
    expect_match(lines[[2L]], "^6 were not found: 1 removed")
    expect_match(lines[[3L]], "^These identifiers are 7 rows")
    expect_match(lines[[4L]], "^2 rows of your table combine")
    # a record without the map's fields reads as before
    old <- omicNormRuvControlList(list(ruv_control_list_count = 5L, ruv_control_list_unmatched = "x"))
    expect_null(old$translated)
    expect_identical(omicNormRuvTranslationText(old, texts, list(all = list(control_count = 3L))), character())
})

# ---- G: the no-list path ------------------------------------------------------------------------------------------------------

test_that("(KIT-322 T12a, G) a run without a list: the registry's request and declaration, no map in any state, the method keeps its section", {
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed = NULL, ruv = TRUE)
    for (name in names(out$states)) {
        expect_null(out$states[[name]]@args$protein_accession_key_map, info = name)
        expect_null(out$states[[name]]@args$protein_accession_key_delim, info = name)
    }
    expect_null(out$run$value$ruv_result$ruv_control_list_translated)
    expect_false(any(RUV_TRANSLATION_RECORD_FIELDS %in% names(out$run$value$ruv_result)))
    entry <- workflowOperationEntry("protein_accession_cleanup")
    chosen <- workflowRequestOperation(NULL, entry, NULL, list(delimiter = ";", aggregation_method = "sum"))
    expect_identical(chosen$declaration$parameters, entry$declaration$parameters)
    expect_identical(chosen$parameters, list(delimiter = ";", aggregation_method = "sum"))
    expect_false(any(QC_PROTECTED_IDENTITY_PARAMETERS %in% entry$declaration$parameters))
    # with a list the variant is selected, its fixed entries are the registry's, and the list's identity is declared
    variant <- protectedFilterOperation("protein_accession_cleanup", NULL)
    expect_identical(variant$fixed, entry$declaration$fixed)
    expect_true(all(QC_PROTECTED_IDENTITY_PARAMETERS %in% variant$parameters))
    expect_true("protein_accession_cleanup" %in% QC_PROTECTED_OPERATIONS)
    with_list <- workflowRequestOperation(NULL, entry, NULL, list(delimiter = ";", aggregation_method = "sum", protected_features = "P1"))
    expect_true(all(QC_PROTECTED_IDENTITY_PARAMETERS %in% with_list$declaration$parameters))
    # the validator lets the list through and refuses a malformed one
    policy <- workflowExecutionPolicy(FALSE)
    request <- list(delimiter = ";", aggregation_method = "sum")
    expect_no_error(validateWorkflowActionParameters("protein_accession_cleanup", c(request, list(protected_features = c("P1", "P2"))), policy))
    expect_error(validateWorkflowActionParameters("protein_accession_cleanup", c(request, list(protected_features = 1:2)), policy),
        class = "workflow_execution_invalid")
})

test_that("(KIT-322 G) the exported method adds the two entries when it rewrites the key, none when it keeps a protein group key", {
    object <- kit322Object()
    cleaned <- kit322Quiet(chooseBestProteinAccession(object, delim = ";", seqinr_obj = dplyr::rename(kit322Fasta(), uniprot_acc = "database_id"),
        seqinr_accession_column = "uniprot_acc", replace_zero_with_na = TRUE, aggregation_method = "sum"))
    expect_setequal(intersect(names(cleaned@args), c("protein_accession_key_map", "protein_accession_key_delim")),
        c("protein_accession_key_map", "protein_accession_key_delim"))
    expect_identical(cleaned@args$protein_accession_key_delim, ";")
    expect_identical(names(cleaned@args$protein_accession_key_map), kit322Keys())
    # DIA-NN's protein group key is kept: no map
    keys <- c("PG1", "PG2")
    design <- kit322Design()
    values <- matrix(21, 2L, 8L, dimnames = list(NULL, design$Run))
    dia <- ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Group = keys, values, check.names = FALSE),
        design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        protein_id_column = "Protein.Group", protein_id_table = data.frame(Protein.Group = keys, Protein.Ids = c("P11111;P22222", "P55555"),
            stringsAsFactors = FALSE), args = list(globalParameters = list(workflow_type = "DIA")))
    kept <- kit322Quiet(chooseBestProteinAccession(dia, delim = ";", seqinr_obj = dplyr::rename(kit322Fasta(), uniprot_acc = "database_id"),
        seqinr_accession_column = "uniprot_acc", replace_zero_with_na = TRUE, aggregation_method = "sum"))
    expect_null(kept@args$protein_accession_key_map)
    expect_identical(kit322Ids(kept), keys)
})

test_that("(KIT-322 T7) guard: a DIA journey (key Protein.Group) keeps found, control count and no map, and no new field", {
    skip_if_not_installed("sva")
    listed <- c(sprintf("PG%02d", 1:6), "PG99")
    out <- kit322Chain(kit322DiaObject(), kit322Fasta(), listed, ruv = TRUE)
    result <- out$run$value$ruv_result
    for (name in names(out$states)) expect_null(out$states[[name]]@args$protein_accession_key_map, info = name)
    expect_identical(out$run$value$ruv_model$control_count, 6L)
    expect_identical(result$ruv_control_list_unmatched, "PG99")
    expect_identical(result$ruv_control_list_count, 7L)
    expect_false(any(RUV_TRANSLATION_RECORD_FIELDS %in% names(result)))
    # the shared design record fields (every other omic) hold none of the new fields
    expect_false(any(RUV_TRANSLATION_RECORD_FIELDS %in% RUV_DESIGN_RECORD_FIELDS))
})

test_that("(KIT-322 T7b) pinned constants and the types of the merged record fields", {
    expect_identical(RUV_CONTROL_NOT_FOUND_REASONS, c("removed_by_a_step", "in_a_group_only", "merged_not_all_listed",
        "dropped_by_cleanup", "not_in_table"))
    expect_identical(RUV_TRANSLATION_RECORD_FIELDS, c("ruv_control_list_translated", "ruv_control_list_not_found_reasons",
        "ruv_control_rows_left_out_merged", "ruv_control_rows_left_out_were_controls"))
    fields <- ruvTranslationRecordFields(list(status = c("translated", "not_in_table", "not_in_table"), left_out = c("a", "b"),
        left_out_were_controls = "a"))
    expect_identical(names(fields), RUV_TRANSLATION_RECORD_FIELDS)
    expect_type(fields$ruv_control_list_translated, "integer")
    expect_type(fields$ruv_control_list_not_found_reasons, "list")
    expect_identical(names(fields$ruv_control_list_not_found_reasons), RUV_CONTROL_NOT_FOUND_REASONS)
    expect_true(all(vapply(fields$ruv_control_list_not_found_reasons, is.integer, logical(1L))))
    expect_identical(fields$ruv_control_list_not_found_reasons$not_in_table, 2L)
    expect_identical(fields$ruv_control_rows_left_out_merged, 2L)
    expect_identical(fields$ruv_control_rows_left_out_were_controls, 1L)
})

test_that("(KIT-322 T11) replay of a record made before: a clean-up step without the list writes no map and gives the earlier counts", {
    skip_if_not_installed("sva")
    listed <- kit322Listed()
    before <- kit322Chain(kit322Object(), kit322Fasta(), listed, ruv = TRUE, cleanup_list = FALSE)
    for (name in names(before$states)) expect_null(before$states[[name]]@args$protein_accession_key_map, info = name)
    result <- before$run$value$ruv_result
    expect_false(any(RUV_TRANSLATION_RECORD_FIELDS %in% names(result)))
    # the earlier (identity) counts: 9 entries unmatched, 5 control rows
    expect_identical(length(result$ruv_control_list_unmatched), 9L)
    expect_identical(before$run$value$ruv_model$control_count, 5L)
    # the same record with the list on its clean-up step gives the head counts (T1)
    after <- kit322Chain(kit322Object(), kit322Fasta(), listed, ruv = TRUE)
    expect_identical(length(after$run$value$ruv_result$ruv_control_list_unmatched), 6L)
    expect_identical(after$run$value$ruv_model$control_count, 7L)
})

test_that("(KIT-322 T7c, F1) without a map a listed protein with no value in any sample is absent from the final id table, as before", {
    skip_if_not_installed("sva")
    listed <- c(sprintf("PG%02d", 1:6), "PG20")
    out <- kit322Chain(kit322DiaObject(empty = "PG20"), kit322Fasta(), listed, ruv = TRUE)
    expect_null(out$states$replicate@args$protein_accession_key_map)
    expect_false("PG20" %in% as.character(out$final@protein_id_table[[out$final@protein_id_column]]))
    expect_false("PG20" %in% kit322Ids(out$final))
})

test_that("(KIT-322 T13b) a list of groups only is not refused and its merged rows count once every group is listed", {
    skip_if_not_installed("sva")
    listed <- c("P11111;P22222;P33333", "P13131;P24242", "P24242;P35353", "P66666;P77777", "P77777;P88888")
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed, ruv = TRUE)
    expect_identical(out$run$value$ruv_result$ruv_control_list_translated, 5L)
    expect_identical(out$run$value$ruv_result$ruv_control_rows_left_out_merged, 0L)
    expect_identical(out$run$value$ruv_model$control_count, 3L)
    expect_identical(out$run$value$ruv_controls_removed, c("P11111", "P24242", "P77777"))
})

test_that("(KIT-322 T9b) the match ids reach D5, D8 and the diagnostics action; the listed list keeps its identity", {
    values <- matrix(stats::rnorm(8L * 6L), 6L, 8L, dimnames = list(paste0("r", 1:6), paste0("s", 1:8)))
    group <- rep(c("A", "B"), each = 4L)
    expect_identical(ruvDiagD5(values, group, control_ids = "listed_only", match_ids = c("r1", "r2", "r3"))$found, 3L)
    expect_identical(ruvDiagD5(values, group, control_ids = "listed_only")$status, "no_control_in_data")
    expect_identical(ruvDiagD8(values, group, control_ids = "listed_only", k = 0L, kernel = NULL, match_ids = c("r1", "r2", "r3"))$usable, 3L)
    expect_identical(ruvDiagD8(values, group, control_ids = "listed_only", k = 0L, kernel = NULL)$usable, 0L)
    captured <- NULL
    local_mocked_bindings(buildRuvDiagnosticsProduct = function(stage, part, inputs, ...) {
        captured <<- list(...)
        list(stage = stage, part = part)
    }, saveWorkflowStateValue = function(...) "reference", .package = "MultiScholaR")
    ruvDiagnosticsActionDisplay(NULL, list(entity_id = "x"), list(stage = "before", part = "cheap", control_ids = c("a", "b"),
        match_ids = c("r1", "r2")), NULL)
    expect_identical(captured$match_ids, c("r1", "r2"))
    expect_identical(captured$control_ids, c("a", "b"))
    # the action reads the map of the state it diagnoses
    listed <- kit322Listed()
    out <- kit322Chain(kit322Object(), kit322Fasta(), listed)
    request <- list(parameters = list(stage = "before", part = "cheap", control_ids = listed, state = NULL),
        input_references = list(state = getDIAStateReference(out$manager)))
    kit322Quiet(withDIAStateScope(out$manager, function() computeWorkflowDiaRuvDiagnosticsAction(out$manager, request, NULL)))
    expect_setequal(captured$match_ids, c("P11111", "P44444", "P55555", "P77777", "Q10001", "Q10002", "Q10003"))
    expect_identical(captured$control_ids, listed)
})

test_that("(KIT-322 T14) the record write path copies the four translation fields into the step's outcomes", {
    skip_if_not_installed("sva")
    out <- kit322Chain(kit322Object(), kit322Fasta(), kit322Listed(), ruv = TRUE)
    local_mocked_bindings(isSavedWorkflowReference = function(x) TRUE,
        hydrateSavedWorkflowEntity = function(store, product) list(value = out$run$value), .package = "MultiScholaR")
    record <- list(config = list(), data = list(products = list(normalization_science = "reference"), slots = list(args = list())))
    outcomes <- workflowRecordStepOutcomes(list(store = NULL), "ruv_corrected", "normalization-ruv", record, list())
    expect_true(all(RUV_TRANSLATION_RECORD_FIELDS %in% names(outcomes)))
    expect_identical(outcomes$ruv_control_list_translated, 4L)
    expect_identical(outcomes$ruv_control_rows_left_out_merged, 2L)
})
