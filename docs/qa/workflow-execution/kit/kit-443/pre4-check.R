# KIT-443 PRE-4 (K443P-04, R10-04): the strain FASTA for both omics and the per-omic mapping at import.
# Runs on a GitHub runner only (run-tests `scripts`), from the package root after the package under test is installed.
#   1. fetches the public PXD020791 FASTA (PRIDE, CC0), checks bytes and sha256 against the values recorded in
#      kit-167/gates/A-strain-fasta.tsv, and writes the record (the FASTA itself is not uploaded);
#   2. fetches the pinned DIAMOND (inst/extdata/diamond-pin.tsv) and verifies it;
#   3. takes the first 300 non-contaminant records as a small fixture and runs the driver sequence of PRE-4 on it:
#      options(MultiScholaR.reference_mapping = TRUE), runReferenceMappingImport() once, runReferenceGenesImport() once
#      with mapping_table = NULL on a synthetic GFF3 of fixture proteins (the real GFF, MANIFEST row 143, is not needed
#      to show the columns), the two writers that feed the integration input; every action is logged;
#   4. the fail-first side: the writers of the base commit (BASE_COMMIT, read with git show) are run on the same
#      mapping; they carry no reference_upid. Passing = the installed writers give reference_upid == UP000008816
#      (not NA) for every feature of both omics and the log shows one mapping pair.
# Usage: Rscript pre4-check.R <out_dir> [base_commit]     Exit status 1 when a check fails.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else "pre4-out"
base_commit <- if (length(args) > 1L) args[[2L]] else "68a6ce57f"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")

main <- function() {
    fasta_url <- "https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/07/PXD020791/BPA_SEP_BPH2900_Contaminants.fasta"
    fasta_bytes <- 14666884
    fasta_sha <- "0ab6a83cd0f15bb201c807df28a85088fd0860fbea1dfdcc6b1e81dc4b8b9abe"
    work <- tempfile("pre4-"); dir.create(work)
    checks <- list()
    note <- function(name, ok, detail = "") {
        checks[[length(checks) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail))
        cat(sprintf("%s %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", name, detail))
    }

    # 1. the public FASTA
    fasta <- file.path(work, "strain.fasta")
    curl::curl_download(fasta_url, fasta, quiet = TRUE)
    got_bytes <- file.size(fasta); got_sha <- digest::digest(file = fasta, algo = "sha256")
    utils::write.table(data.frame(url = fasta_url, bytes = got_bytes, sha256 = got_sha, expected_bytes = fasta_bytes,
        expected_sha256 = fasta_sha), file.path(out_dir, "fasta-record.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    note("fasta_bytes_and_sha256", identical(as.numeric(got_bytes), fasta_bytes) && identical(got_sha, fasta_sha),
        sprintf("%s bytes, sha256 %s", got_bytes, got_sha))
    lines <- readLines(fasta, warn = FALSE)
    heads <- which(startsWith(lines, ">"))
    cat(sprintf("records: %d; first headers: %s\n", length(heads), paste(substr(lines[head(heads, 3)], 1, 60), collapse = " | ")))

    # 2. the pinned DIAMOND
    pin <- readDiamondPin(); pin <- pin[pin$platform == "linux", ]
    archive <- file.path(work, "diamond.tar.gz")
    curl::curl_download(pin$archive_url, archive, quiet = TRUE)
    note("diamond_archive_sha256", identical(digest::digest(file = archive, algo = "sha256"), pin$archive_sha256), pin$version)
    utils::untar(archive, exdir = file.path(work, "diamond"))
    exe <- file.path(work, "diamond", pin$executable_path); Sys.chmod(exe, "0755")
    Sys.setenv(MSR_DIAMOND = exe); resetDiamondCheck()

    # 3. the fixture and the driver sequence
    ends <- c(heads[-1L] - 1L, length(lines))
    keep <- which(!grepl("contaminant|^>(CON|REV|cRAP)|_HUMAN|_BOVIN", lines[heads], ignore.case = TRUE))
    keep <- head(keep, 300L)
    fixture <- file.path(work, "fixture.fasta")
    writeLines(unlist(lapply(keep, function(i) lines[heads[i]:ends[i]])), fixture)
    note("fixture_records", length(keep) == 300L, length(keep))

    options(MultiScholaR.reference_mapping = TRUE)
    root <- tempfile("pre4-owner-"); dir.create(root)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "pre4", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    log <- data.frame(action = character(), ok = logical(), time = character())
    act <- function(name, expr) {
        value <- expr
        log[nrow(log) + 1L, ] <<- list(name, isTRUE(value$ok), format(Sys.time(), tz = "Australia/Sydney", usetz = TRUE))
        value
    }
    mapped <- act("runReferenceMappingImport", runReferenceMappingImport(manager, fixture, "UP000008816"))
    note("mapping_ran", mapped$ok, if (!mapped$ok) mapped$message else sprintf("%d strain proteins", mapped$result$counts$strain_proteins))
    stored <- readReferenceMapping(manager)
    one <- stored$mapping$strain_accession[stored$mapping$map_status == "one_to_one"]
    note("fixture_has_one_to_one", length(one) >= 10L, length(one))
    gff <- file.path(work, "fixture.gff")
    tags <- sprintf("FIX_%04d", seq_along(head(one, 20L)))
    writeLines(c("##gff-version 3", unlist(lapply(seq_along(tags), function(i) c(
        sprintf("NZ_X.1\tRefSeq\tgene\t%d\t%d\t.\t+\t.\tID=gene-%s;gbkey=Gene;gene_biotype=protein_coding;locus_tag=%s", i * 1000, i * 1000 + 299, tags[i], tags[i]),
        sprintf("NZ_X.1\tProtein Homology\tCDS\t%d\t%d\t.\t+\t0\tID=cds-%s;locus_tag=%s;protein_id=%s", i * 1000, i * 1000 + 299, one[i], tags[i], one[i]))))), gff)
    genes <- act("runReferenceGenesImport", runReferenceGenesImport(manager, gff, mapping_table = NULL))
    note("genes_ran", genes$ok, if (!genes$ok) genes$message else "")
    utils::write.table(log, file.path(out_dir, "call-log.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    note("one_mapping_pair", identical(log$action, c("runReferenceMappingImport", "runReferenceGenesImport")), paste(log$action, collapse = ","))

    # 4. the writers: installed (head) and base
    upid <- if (exists("referenceMappingUpid", envir = ns)) referenceMappingUpid(stored$record) else NA_character_
    prot_ids <- head(stored$mapping$strain_accession, 30L)
    base_env <- new.env(parent = ns)
    for (f in c("R/utils_workflow_dia_summary.R", "R/utils_workflow_reference_mapping.R")) {
        src <- system2("git", c("show", sprintf("%s:%s", base_commit, f)), stdout = TRUE)
        eval(parse(text = src), envir = base_env)
    }
    writers <- function(env, with_upid) {
        p <- if (with_upid) env$protIntegrationInputFeatures(prot_ids, NULL, mapping = stored$mapping, upid = upid) else
            env$protIntegrationInputFeatures(prot_ids, NULL, mapping = stored$mapping)
        t0 <- data.frame(feature_id = tags, stringsAsFactors = FALSE)
        t <- if (with_upid) env$trxReferenceMappingFeatures(t0, readReferenceGenes(manager), upid = upid) else
            env$trxReferenceMappingFeatures(t0, readReferenceGenes(manager))
        list(proteomics = p, transcriptomics = t)
    }
    base <- writers(base_env, FALSE)
    head_w <- writers(ns, "upid" %in% names(formals(get("protIntegrationInputFeatures", envir = ns))))
    cols <- c("reference_accession_used", "map_status", "reference_upid")
    for (omic in c("proteomics", "transcriptomics")) {
        note(sprintf("base_%s_lacks_reference_upid (fail-first state)", omic), !"reference_upid" %in% names(base[[omic]]),
            paste(intersect(cols, names(base[[omic]])), collapse = ","))
        f <- head_w[[omic]]
        ok <- all(cols %in% names(f)) && !anyNA(f$reference_upid) && all(f$reference_upid == "UP000008816")
        note(sprintf("installed_%s_reference_upid_filled", omic), ok,
            sprintf("%d features; reference_upid %s; map_status %s", nrow(f),
                paste(unique(f$reference_upid), collapse = "/"), paste(names(table(f$map_status)), table(f$map_status), collapse = " ")))
    }
    note("mapping_sha256_recorded", !is.na(stored$record$value[stored$record$field == "mapping_sha256"]),
        stored$record$value[stored$record$field == "mapping_sha256"])
    result <- do.call(rbind, checks)
    utils::write.table(result, file.path(out_dir, "pre4-result.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    all(result$ok)
}
environment(main) <- new.env(parent = ns)
quit(status = if (isTRUE(main())) 0L else 1L)
