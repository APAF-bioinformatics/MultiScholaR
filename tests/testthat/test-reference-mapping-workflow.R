# KIT-167 section 10 and 7: identity, store round trip, replay offline, compute-again, record sheet, Methods text,
# a curated mapping without network. The engine is the stub of helper-reference-mapping.R.

k167Map <- function(strain, ...) {
    stub <- k167StubDiamond()
    k167UseStubEngine(stub)
    mapStrainToReference(strain$path, "UP000000750", ...)
}

test_that("a curated mapping runs end to end with no network call and pairs each protein with its source", {
    k167NoNetwork()
    strain <- k167StrainFromReference()
    result <- k167Map(strain)
    expect_identical(nrow(result$mapping), 60L)
    expect_identical(result$counts$by_status$one_to_one, 60L)
    expect_identical(result$mapping$reference_accession_used, strain$reference_accessions)
    expect_true(all(grepl("^SPy_[0-9]{4}", result$mapping$reference_locus[!is.na(result$mapping$reference_locus)])))
    expect_true(all(is.na(result$mapping$reference_string_id)))
    expect_identical(result$provenance$reference_upid, "UP000000750")
    expect_identical(result$provenance$reference_release, "2026_04")
    expect_equal(result$identity_summary$median, 99.5)
    expect_false(result$identity_summary$caution)
})

test_that("the identity changes with each setting and not with the thread count", {
    strain <- k167StrainFromReference()
    base <- k167Map(strain)$provenance
    sha <- function(p) referenceMappingIdentity(p)$sha256
    expect_identical(sha(base), sha(k167Map(strain, threads = 2L)$provenance))
    for (changed in list(list(coverage = 70), list(evalue = 1e-6), list(min_identity = 40),
        list(header_classes = c("refseq", "plain")))) {
        expect_false(identical(sha(base), sha(do.call(k167Map, c(list(strain), changed))$provenance)),
            info = names(changed))
    }
    other_engine <- base
    other_engine$engine_sha256 <- strrep("b", 64)
    expect_false(identical(sha(base), sha(other_engine)))
})

test_that("min_identity NULL gives the table without a floor; a floor changes the table and the identity", {
    strain <- k167StrainFromReference()
    none <- k167Map(strain)
    expect_identical(none$mapping, k167Map(strain, min_identity = NULL)$mapping)
    floored <- k167Map(strain, min_identity = 99.9)
    expect_identical(floored$counts$by_status$one_to_one, 0L)
    expect_false(identical(none$provenance$mapping_sha256, floored$provenance$mapping_sha256))
})

test_that("the store round trip, replay offline and the reuse rule", {
    manager <- k167Owner()
    strain <- k167StrainFromReference()
    result <- k167Map(strain)
    storeReferenceMapping(manager, result, inputs = c(reference_mapping_strain_fasta = strain$path))
    stored <- readReferenceMapping(manager)
    expect_identical(canonicalReferenceMappingText(stored$mapping), canonicalReferenceMappingText(result$mapping))
    expect_identical(manager$.context$snapshot$file_dependencies$reference_mapping_strain_fasta$sha256,
        digest::digest(file = strain$path, algo = "sha256"))
    withr::local_envvar(MSR_DIAMOND = file.path(tempdir(), "no-diamond-here"))
    replayed <- replayReferenceMapping(manager)
    expect_identical(canonicalReferenceMappingSha256(replayed), result$provenance$mapping_sha256)
    expect_true(referenceMappingReusable(stored, referenceMappingIdentity(result$provenance)$sha256))
    expect_false(referenceMappingReusable(stored, strrep("c", 64)))
})

test_that("compute-again is refused in words without the engine and equals the stored table with it", {
    manager <- k167Owner()
    strain <- k167StrainFromReference()
    storeReferenceMapping(manager, k167Map(strain))
    withr::local_envvar(MSR_DIAMOND = file.path(tempdir(), "no-diamond-here"))
    withr::local_options(MultiScholaR.diamond_path = NULL)
    expect_error(computeReferenceMappingAgain(manager, strain$path, "UP000000750"),
        class = "reference_mapping_engine_missing")
    k167UseStubEngine(k167StubDiamond())
    again <- computeReferenceMappingAgain(manager, strain$path, "UP000000750")
    expect_true(again$identical)
})

test_that("the record sheet carries what A14 lists and the Methods paragraph states the applicability", {
    sheet <- referenceMappingRecordSheet(k167Map(k167StrainFromReference()))
    for (field in c("reference", "uniprot_upid", "uniprot_release", "strain_fasta_sha256", "reference_fasta_sha256",
        "reference_xref_sha256", "string_species", "string_status", "kegg_code", "engine", "engine_version",
        "engine_sha256", "coverage", "evalue", "min_identity", "count_one_to_one", "share_one_way", "identity_median",
        "identity_p05", "identity_share_below_40", "applicability", "mapping_sha256", "identity_sha256")) {
        expect_true(field %in% sheet$field, info = field)
    }
    expect_identical(sheet$value[sheet$field == "string_status"], "unavailable")
    methods <- referenceMappingMethodsText(sheet)
    expect_match(methods, referenceMappingTexts$applicability, fixed = TRUE)
    expect_match(methods, "UP000000750", fixed = TRUE)
    expect_match(methods, "2026_04", fixed = TRUE)
    expect_match(methods, "60 of 60 strain proteins", fixed = TRUE)
})

test_that("the gate is off by default", {
    withr::local_options(MultiScholaR.reference_mapping = NULL)
    expect_false(referenceMappingEnabled())
})

test_that("the transcriptomics features are unchanged without a gene table and gain the gene columns with one", {
    features <- data.frame(feature_id = c("T_0001", "T_0002", "X_9"), display_name = c("thrL", "T_0002", "X_9"),
        stringsAsFactors = FALSE)
    expect_identical(trxReferenceMappingFeatures(features, NULL), features)
    genes <- data.frame(gene_id = c("T_0001", "T_0002"), locus_tag = c("T_0001", "T_0002"),
        reference_accession_used = c("P1", NA), map_status = c("one_to_one", "no_protein"), gene_length = c(300, 401),
        stringsAsFactors = FALSE)
    with <- trxReferenceMappingFeatures(features, genes, upid = "UP000008816")
    expect_identical(with[names(features)], features)
    # KIT-433: the reference's UniProt proteome id, a constant column with the gene columns.
    expect_identical(with$reference_upid, rep("UP000008816", 3L))
    expect_identical(trxReferenceMappingFeatures(features, genes)$reference_upid, rep(NA_character_, 3L))
    expect_identical(trxReferenceMappingFeatures(features, NULL, upid = "UP000008816"), features)
    expect_identical(with$reference_accession_used, c("P1", NA, NA))
    expect_identical(with$map_status, c("one_to_one", "no_protein", NA))
    expect_identical(with$gene_length, c(300, 401, NA))
})

test_that("KIT-433: the reference's UPID is read from a stored mapping's record sheet, NA when there is none", {
    record <- data.frame(field = c("reference", "uniprot_upid"), value = c("Staphylococcus aureus NCTC 8325", "UP000008816"),
        stringsAsFactors = FALSE)
    expect_identical(referenceMappingUpid(record), "UP000008816")
    expect_identical(referenceMappingUpid(NULL), NA_character_)
    expect_identical(referenceMappingUpid(record[1L, ]), NA_character_)
    expect_identical(referenceMappingUpid(data.frame(field = "uniprot_upid", value = "", stringsAsFactors = FALSE)), NA_character_)
})

test_that("a caller's scratch folder and the files in it survive the mapping (audit K167-I02)", {
    scratch <- tempfile("k167-caller-scratch-")
    dir.create(scratch)
    kept <- file.path(scratch, "keep-me.txt")
    writeLines("the caller's file", kept)
    result <- k167Map(k167StrainFromReference(), scratch = scratch)
    expect_identical(result$counts$by_status$one_to_one, 60L)
    expect_true(dir.exists(scratch))
    expect_true(file.exists(kept))
    expect_identical(readLines(kept), "the caller's file")
    expect_identical(list.files(scratch), "keep-me.txt")
})

test_that("VAL-1184 D2: a mapping made on the pending owner survives the first import binding the owner", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    source_dir <- file.path(root, "source")
    dir.create(source_dir)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- list2env(list(state_update_trigger = NULL))
    pending <- createDIASessionOwner(workflow, list(source_dir = source_dir), session)
    withr::defer(closeDIAStateAdapter(workflow$state_manager %||% pending))
    workflow$state_manager <- pending
    strain <- k167StrainFromReference()
    result <- k167Map(strain)
    storeReferenceMapping(pending, result, inputs = c(reference_mapping_strain_fasta = strain$path))

    bound <- initializeDIANativeImport(workflow, list(source_dir = source_dir), session, "maxquant", data_type = "protein")

    expect_false(identical(bound, pending))
    stored <- readReferenceMapping(bound)
    expect_false(is.null(stored))
    expect_identical(canonicalReferenceMappingText(stored$mapping), canonicalReferenceMappingText(result$mapping))
    expect_identical(replayReferenceMapping(bound) |> canonicalReferenceMappingSha256(), result$provenance$mapping_sha256)
    expect_identical(bound$.context$snapshot$file_dependencies$reference_mapping_strain_fasta$sha256,
        digest::digest(file = strain$path, algo = "sha256"))
})

test_that("VAL-1184 D2: a gene table made on the pending transcriptomics owner survives the binding at import", {
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    source_dir <- file.path(root, "source")
    dir.create(source_dir)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- list2env(list(state_update_trigger = NULL))
    pending <- createWorkflowSessionOwner(workflow, list(source_dir = source_dir), session, omic_type = "transcriptomics")
    withr::defer(closeDIAStateAdapter(workflow$state_manager %||% pending))
    workflow$state_manager <- pending
    gff <- tempfile(fileext = ".gff")
    writeLines(c("##gff-version 3",
        "NZ_X.1\tRefSeq\tgene\t100\t399\t.\t+\t.\tID=gene-T_0001;Name=thrL;gene=thrL;gene_biotype=protein_coding;locus_tag=T_0001",
        "NZ_X.1\tProtein Homology\tCDS\t100\t399\t.\t+\t0\tID=cds-WP_000001.1;Parent=gene-T_0001;gene=thrL;locus_tag=T_0001;protein_id=WP_000001.1",
        "NZ_X.1\tRefSeq\tgene\t500\t900\t.\t+\t.\tID=gene-T_0002;Name=thrA;gene=thrA;gene_biotype=protein_coding;locus_tag=T_0002",
        "NZ_X.1\tProtein Homology\tCDS\t500\t900\t.\t+\t0\tID=cds-WP_000002.1;Parent=gene-T_0002;gene=thrA;locus_tag=T_0002;protein_id=WP_000002.1"), gff)
    mapping <- data.frame(strain_accession = c("WP_000001.1", "WP_000002.1"), reference_accession_used = c("P1", "P2"),
        map_status = "one_to_one", stringsAsFactors = FALSE)
    genes <- matchStrainGenesToProteins(gff, mapping = mapping)
    storeReferenceGenes(pending, genes, inputs = c(reference_mapping_annotation = gff))
    expect_false(is.null(readReferenceGenes(pending)))

    bound <- bindDIASessionOwnerType(pending, NULL, "TRANSCRIPTOMICS", workflow, session, list(source_dir = source_dir))

    stored <- readReferenceGenes(bound)
    expect_false(is.null(stored))
    expect_identical(sort(stored$locus_tag), c("T_0001", "T_0002"))
    expect_identical(bound$.context$snapshot$file_dependencies$reference_mapping_annotation$sha256,
        digest::digest(file = gff, algo = "sha256"))
})
