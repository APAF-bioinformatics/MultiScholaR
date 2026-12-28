# The report and the Methods paragraph. Setup: helper-integration-record.R.

test_that("KIT-239 (L4): the report has a Limitations section after the Methods draft, with the record's numbers", {
    testthat::skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
    withr::local_options(MultiScholaR.integration_gui = TRUE)
    rt <- integrationRecordTexts()
    gt <- integrationGuiTexts()
    keys <- c("limits_lead", "limits_samples", "limits_fixed_samples", "limits_fixed_missing", "limits_fixed_averaged",
        "limits_fixed_model", "limits_fixed_check", "limits_services_none")
    expect_true("section_limitations" %in% names(rt))
    expect_true(all(keys %in% names(gt)), info = paste("absent:", paste(setdiff(keys, names(gt)), collapse = ", ")))
    project <- intRecProject()
    journey <- intRecJourney(project)
    bundle <- integrationWriteRecordBundle(journey$manager, file.path(project$root, "html"), format = "html")
    # pandoc wraps long lines and makes apostrophes typographic: compare with whitespace collapsed and both decoded.
    norm <- function(x) gsub("\\s+", " ", gsub("&#39;|&#x27;|&rsquo;|&#8217;|\u2019", "'", paste(x, collapse = " ")))
    page <- norm(readLines(bundle$files[[4L]], warn = FALSE, encoding = "UTF-8"))
    escape <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
    heading_at <- function(text) regexpr(sprintf("<h1[^>]*>\\s*%s\\s*</h1>", escape(text)), page, perl = TRUE)
    heading <- if ("section_limitations" %in% names(rt)) rt[["section_limitations"]] else "Limitations"
    at <- heading_at(heading)
    methods_at <- heading_at(rt[["section_methods"]])
    inputs_at <- heading_at(rt[["section_inputs"]])
    expect_gt(at, 0L)
    expect_gt(at, methods_at)
    expect_lt(at, inputs_at)
    if (at > 0L && inputs_at > at && all(keys %in% names(gt))) {
        section <- substr(page, at, inputs_at)
        for (key in c("limits_lead", "limits_fixed_samples", "limits_fixed_missing", "limits_fixed_averaged",
            "limits_fixed_model", "limits_fixed_check", "limits_services_none")) {
            expect_true(grepl(norm(gt[[key]]), section, fixed = TRUE), info = key)
        }
        # The tab-only sentence on the services is not the report's.
        expect_false(grepl(norm(gt[["limits_fixed_services"]]), section, fixed = TRUE))
        # The record's counts.
        record <- jsonlite::read_json(bundle$files[[1L]], simplifyVector = FALSE)
        matching <- record$analyses$integration_mofa_model$integration$matching
        samples <- nrow(integrationRecordFrame(matching$samples))
        expect_true(grepl(norm(sprintf(gt[["limits_samples"]], samples, as.integer(matching$shared_samples))), section,
            fixed = TRUE))
        # AUDIT-KIT-239-impl I05: the missing-samples and runs-averaged counts, computed here from the record's tables.
        frame <- integrationRecordFrame(matching$samples)
        views <- as.character(integrationRecordFrame(matching$view_summary)$view)
        missing <- sum(as.integer(frame$views_present) < length(views))
        expect_gt(missing, 0L)
        expect_true(grepl(norm(sprintf(gt[["limits_missing_samples"]], missing, samples)), section, fixed = TRUE))
        for (view in views) {
            runs <- as.character(frame[[paste0(view, "_runs")]])
            runs[is.na(runs)] <- ""
            runs <- lengths(strsplit(runs, ";", fixed = TRUE))
            if (any(runs > 1L)) {
                expect_true(grepl(norm(sprintf(gt[["limits_averaged_item"]], view, sum(runs > 1L), sum(runs > 0L),
                    max(runs))), section, fixed = TRUE), info = view)
            }
        }
        message(sprintf("KIT-239 L4: Limitations at %d, after Methods (draft) at %d, before %s at %d; %d samples, %d shared",
            at, methods_at, rt[["section_inputs"]], inputs_at, samples, as.integer(matching$shared_samples)))
    }
})

test_that("KIT-239 (L5): the report's limitations read the record: its samples, the enrichment releases, or none", {
    reader <- get0("integrationRecordLimitationFacts", envir = asNamespace("MultiScholaR"), inherits = FALSE)
    expect_true(is.function(reader))
    if (is.function(reader)) {
        project <- intRecProject()
        journey <- intRecJourney(project)
        json <- file.path(project$root, "record.json")
        writeWorkflowAnalysisRecord(journey$manager, json)
        read <- jsonlite::read_json(json, simplifyVector = FALSE)
        matching <- read$analyses$integration_mofa_model$integration$matching
        # (i) The record's samples; no enrichment was run, so no service.
        facts <- reader(read)
        expect_identical(facts$samples, nrow(integrationRecordFrame(matching$samples)))
        expect_identical(facts$shared, as.integer(matching$shared_samples))
        expect_identical(facts$services, character())
        # AUDIT-KIT-239-impl I05: the missing-samples and runs-averaged counts, computed here from the record's tables.
        frame <- integrationRecordFrame(matching$samples)
        views <- as.character(integrationRecordFrame(matching$view_summary)$view)
        expect_identical(facts$missing, sum(as.integer(frame$views_present) < length(views)))
        repeated <- vapply(views, function(view) {
            runs <- as.character(frame[[paste0(view, "_runs")]])
            runs[is.na(runs)] <- ""
            sum(lengths(strsplit(runs, ";", fixed = TRUE)) > 1L)
        }, integer(1), USE.NAMES = FALSE)
        expect_identical(facts$averaged$view, views)
        expect_identical(facts$averaged$repeated, repeated)
        # (ii) One complete KEGG enrichment: its recorded release, in the record's own form.
        planted <- read
        planted$analyses$integration_mofa_model$integration$enrichment <- list(list(complete = TRUE, factor = "Factor1",
            view = "metabolomics", database = "kegg", service = list(release = "KEGG Release 115.0"),
            settings = list(correlation_method = "spearman", min_samples = 3L),
            direction = list(feature_id = "M1", view = "metabolomics", sign = 1L),
            ranking_counts = list(features = 10L, ranked = 10L), mapping_counts = list(mapped = 5L), tests = 3L,
            family = "Factor1, metabolomics", stored_sha256 = strrep("e", 64L)))
        expect_identical(reader(planted)$services, "KEGG Release 115.0")
        # AUDIT-KIT-239-impl I06: an enrichment recorded but not readable (complete = FALSE) is not "none run": the
        # services are not known, so the report prints the sentence true for every run.
        unreadable <- planted
        unreadable$analyses$integration_mofa_model$integration$enrichment[[1L]]$complete <- FALSE
        expect_null(reader(unreadable)$services)
        expect_true("services" %in% names(reader(unreadable)))
        # (iii) An incomplete block: no facts, and the report's text for that case says the numbers could not be read,
        # never "None recorded.".
        incomplete <- read
        incomplete$analyses$integration_mofa_model$integration$complete <- FALSE
        expect_null(reader(incomplete))
        none <- integrationLimitationsText(NULL)
        expect_true(integrationGuiTexts()[["limits_not_computed"]] %in% none)
        expect_false(integrationRecordTexts()[["none_recorded"]] %in% none)
    }
})

test_that("KIT-246: the Methods paragraph's scaling sentence states the simulations' numbers", {
    # INT-31 corrects INT-24's evidence sentence: the z-score's sentence said "weak factors" (undefined) and "otherwise
    # made no practical difference" (KIT-151 d: inconclusive at 20 samples without missing values). One journey with
    # the default scaling; the paragraph as built and as read back from JSON. E2 and E5 (the owner's words and the
    # agreement with the Model tab's help) were added with the fix.
    old <- paste("each scaled to mean 0 and standard deviation 1 after the selection (which used the unscaled values);",
        "in simulation, with few samples and missing values this scaling improved the recovery of weak factors, and",
        "otherwise made no practical difference.")
    project <- intRecProject()
    journey <- intRecJourney(project)
    record <- buildWorkflowAnalysisRecord(journey$manager)
    json <- file.path(project$root, "record.json")
    writeWorkflowAnalysisRecord(journey$manager, json)
    read <- jsonlite::read_json(json, simplifyVector = FALSE)
    t <- integrationRecordTexts()
    # E1: every record prints the table's sentence, and not the old one.
    for (methods in list(built = integrationMethodsText(record), json = integrationMethodsText(read))) {
        expect_true(grepl(t[["methods_scaling_feature_zscore"]], methods, fixed = TRUE))
        expect_false(grepl("weak factors", methods, fixed = TRUE))
        expect_false(grepl("no practical difference", methods, fixed = TRUE))
        expect_false(grepl(old, methods, fixed = TRUE))
    }
    # G1: a record whose scaling is "none" keeps its own sentence (the value replaced in the record's encoded form).
    parameters <- read$analyses$integration_mofa_model$parameters
    hit <- vapply(parameters, \(parameter) identical(integrationRecordScalar(parameter$name), "scaling"), logical(1))
    expect_identical(sum(hit), 1L)
    parameters[[which(hit)]]$value <- encodeWorkflowRecordValue("none")
    read$analyses$integration_mofa_model$parameters <- parameters
    unscaled <- integrationMethodsText(read)
    expect_true(grepl(t[["methods_scaling_none"]], unscaled, fixed = TRUE))
    expect_true(grepl("without per-feature scaling.", unscaled, fixed = TRUE))
    expect_false(grepl(t[["methods_scaling_feature_zscore"]], unscaled, fixed = TRUE))
    # E2: the owner's words (VAL-293, option (a), without the effect size): the numbers, the criterion and the
    # condition; the two other results neither called small nor none.
    sentence <- t[["methods_scaling_feature_zscore"]]
    for (term in c("26 rather than 12 of 30", "29 rather than 26 of 30", "30 of 30 either way",
        "a correlation of at least 0.9", "missing", "could not be told from none")) {
        expect_true(grepl(term, sentence, fixed = TRUE), info = term)
    }
    expect_false(grepl("weak", sentence, ignore.case = TRUE))
    for (phrase in c("no practical difference", "too small", "there was none", "rose by")) {
        expect_false(grepl(phrase, sentence, fixed = TRUE), info = phrase)
    }
    # E5: the Methods sentence and the Model tab's help end with one shared passage, so they cannot differ.
    help <- integrationGuiTexts()[["help_scaling"]]
    evidence <- integrationScalingEvidenceText()
    expect_true(endsWith(sentence, evidence))
    expect_true(endsWith(help, evidence))
    # VAL-305: the four phrases of the text the owner was shown are in the one shared passage (so in both texts), and
    # the passage's last sentence (VAL-251) is unchanged.
    for (phrase in c("made for this software", "(two groups of 10)", "this scaling", "of four data sets")) {
        expect_true(grepl(phrase, evidence, fixed = TRUE), info = phrase)
        expect_true(grepl(phrase, sentence, fixed = TRUE) && grepl(phrase, help, fixed = TRUE), info = phrase)
    }
    expect_true(endsWith(evidence, paste("Without missing values the difference could not be told from none (29 rather",
        "than 26 of 30); with 60 samples the pattern was recovered closely in 30 of 30 either way.")))
    for (term in c("26 rather than 12 of 30", "29 rather than 26 of 30", "30 of 30 either way",
        "could not be told from none", "a correlation of at least 0.9 with the true pattern",
        "a tenth of the features of the two smallest")) {
        expect_true(grepl(term, sentence, fixed = TRUE) && grepl(term, help, fixed = TRUE), info = term)
    }
    for (phrase in c("too small", "there was none")) {
        expect_false(grepl(phrase, help, fixed = TRUE) || grepl(phrase, sentence, fixed = TRUE), info = phrase)
    }
})

test_that("VAL-1206 (APP-01, 02, 04, 05): batch per sample, the workflow name, the pairing test in the Methods and no empty fields", {
    project <- intRecProject(pairs = TRUE)
    journey <- intRecJourney(project)
    record <- buildWorkflowAnalysisRecord(journey$manager)
    # APP-04: an integration record is not an "LFQ" record.
    expect_identical(record$workflow, "integration")
    block <- record$analyses$integration_mofa_model$integration
    # APP-01: the declared batch (the sample's own number, KO_5 and WT_5 one pair) beside the group, in the record, the saved
    # design file and the report's sample table.
    samples <- block$matching$samples
    expect_identical(names(samples)[1:3], c("biological_sample", "group", "batch"))
    expect_identical(samples$batch, sprintf("pair%02d", as.integer(sub("^.*_", "", samples$biological_sample))))
    design <- utils::read.delim(block$matching$confirmation$design_file, stringsAsFactors = FALSE)
    expect_identical(design$batch, samples$batch)
    expect_true("batch" %in% names(integrationRecordTables(record)$integration_samples))
    # APP-02: the test did not run (cannot_test), so the Methods say nothing of it; with a table that ran, they do, and
    # the settings carry its rows.
    expect_false(grepl("re-pairing the samples", integrationMethodsText(record), fixed = TRUE))
    ran <- record
    ran$analyses$integration_mofa_model$integration$results$pairing_association <- data.frame(factor = c("Factor1", "Factor2"),
        status = "tested", permutations = 720, p_floor = 1 / 720, adjusted_over = 2L, within_share_percent = c(60, 10),
        within_share_adjusted_percent = c(55, -3), named = c(TRUE, FALSE), stringsAsFactors = FALSE)
    methods <- integrationMethodsText(ran)
    expect_match(methods, "factor named: Factor1", fixed = TRUE)
    expect_match(methods, "adjusted across the 2 factors tested", fixed = TRUE)
    expect_match(methods, "All 720 arrangements were compared, none sampled, so a p-value is never smaller than 0.00139", fixed = TRUE)
    settings <- integrationRecordTables(ran)$integration_settings
    expect_true(all(c("pairing_test", "pairing_arrangements", "pairing_p_floor", "pairing_p_adjust") %in% settings[[3L]]))
    expect_identical(settings[[4L]][settings[[3L]] == "pairing_arrangements"], "720")
    expect_false("pairing_test" %in% integrationRecordTables(record)$integration_settings[[3L]])
    # APP-05: a STRING entry has no strength of the factor and no organism of KEGG or Reactome, and the lines have no empty
    # field ("Strength of the factor in this data set: ", "Settings: ").
    ran$analyses$integration_mofa_model$integration$enrichment <- list(list(complete = TRUE, factor = "Factor1",
        view = "proteomics_a", database = "string", service = list(version = list(string_version = "12.0"), host = "string-db.org"),
        settings = integrationRecordEnrichmentSettings(list(correlation_method = "spearman", min_samples = 3L, kegg_organism = "hsa",
            reactome_organism = "Homo sapiens"), "string"),
        direction = list(feature_id = "P1", view = "proteomics_a", sign = 1L), ranking_counts = list(features = 10L, ranked = 10L),
        mapping_counts = list(mapped = 5L), terms_in_table = 3L, family = "terms", stored_sha256 = strrep("e", 64L)))
    entry <- ran$analyses$integration_mofa_model$integration$enrichment[[1L]]
    expect_null(entry$settings$kegg_organism)
    expect_null(entry$settings$reactome_organism)
    lines <- integrationStudyParameterLines(ran)
    expect_true(any(grepl("Terms or pathways in the table: 3", lines, fixed = TRUE)))
    expect_false(any(grepl("Strength of the factor in this data set: *(;|$)", lines)))
    expect_false(any(grepl("Settings: *$", lines)))
})

# UX review G1-23: a new sample table, confirmed after the training, leaves the model and its results of the earlier one.
