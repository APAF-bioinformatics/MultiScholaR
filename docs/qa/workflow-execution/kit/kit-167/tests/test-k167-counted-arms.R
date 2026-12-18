# The counted check arms (arms-k167.R, K167D-05/08/12): unit tables, roles, thread parsing, the V4 observation over both
# tables, the V9 cell text with its 20 deletion values, and V6's six V7 fields. Mapping is stubbed (DIAMOND is not run).

arms <- k167Source("arms-k167.R")
for (f in c("construct-v8.R", "checks.R", "score-k167.R")) {
    e <- k167Source(f)
    for (n in ls(e, all.names = TRUE)) assign(n, get(n, e), arms)
}
arms$K167_CHECK_SET <- "counted"

test_that("T-CA-1: the counted check units are the 45 declared ones, each with roles; thread ids parse robustly (K167D-12)", {
    ck <- arms$k167CheckUnits()
    expect_identical(nrow(ck), 45L)
    expect_identical(anyDuplicated(ck$unit), 0L)
    expect_true("v6_B36_map_t1_rep" %in% ck$unit)
    expect_false(any(grepl("_t4_rep$", ck$unit)))
    for (u in ck$unit) expect_gt(length(arms$k167CheckRoles(u)), 1L)
    expect_identical(arms$k167CheckRoles("v2_shuffle_BPH2900")[["fasta"]], "ref_UP000008816_fasta")
    expect_identical(arms$k167CheckRoles("v9_KPC2")[["genome_gff"]], "genome_UP000000265_gff")
    expect_identical(arms$k167CheckRoles("v4_HKU419")[["dda"]], "dda_HKU419_mq|txt/proteinGroups.txt")
    expect_identical(arms$k167UnitThreads("v6_B36_map_t1_rep"), 1L)
    expect_identical(arms$k167UnitThreads("v6_B36_tantan_t1"), 1L)
    expect_identical(arms$k167UnitThreads("v6_B36_map_t4"), 4L)
    expect_error(arms$k167UnitThreads("v6_B36_map"), "no threads")
    expect_identical(arms$k167UnitStrain("v6_BPH2900_map_t1_rep"), "BPH2900")
})

test_that("T-CA-2: the DDA join rule is the shell's (exact, stripped, ambiguous, unresolved)", {
    j <- arms$k167JoinDda(c("WP_1.1", "WP_2.1", "WP_3.1", "WP_4.3", "WP_9.1"), c("WP_1.1", "WP_2.2", "WP_4.1", "WP_4.2"))
    expect_identical(j$exact, "WP_1.1")
    expect_identical(j$stripped, "WP_2.1")
    expect_identical(j$ambiguous, "WP_4.3")
    expect_setequal(j$unresolved, c("WP_3.1", "WP_9.1"))
})

counted_toy_annotation <- function(dir) {
    gff <- c("##gff-version 3",
             "chr1\tx\tgene\t100\t190\t.\t+\t.\tID=g1;locus_tag=L1",
             "chr1\tx\tCDS\t100\t190\t.\t+\t0\tID=c1;Parent=g1;locus_tag=L1;protein_id=WP_1.1",
             "chr1\tx\tgene\t300\t390\t.\t+\t.\tID=g2;locus_tag=L2",
             "chr1\tx\tCDS\t300\t390\t.\t+\t0\tID=c2;Parent=g2;locus_tag=L2;protein_id=WP_2.2",
             "chr1\tx\tgene\t500\t590\t.\t+\t.\tID=g3;locus_tag=L3",
             "chr1\tx\tCDS\t500\t590\t.\t+\t0\tID=c3;Parent=g3;locus_tag=L3;protein_id=WP_2.2",
             "chr1\tx\tCDS\t700\t790\t.\t+\t0\tID=c4;locus_tag=L4;pseudo=true")
    gtf <- c("chr1\tx\tCDS\t100\t190\t.\t+\t0\tgene_id \"L1\"; locus_tag \"L1\";",
             "chr1\tx\tCDS\t300\t390\t.\t+\t0\tgene_id \"L2\"; locus_tag \"L2\";",
             "chr1\tx\tCDS\t500\t590\t.\t+\t0\tgene_id \"L3\"; locus_tag \"L3\";",
             "chr1\tx\tCDS\t700\t790\t.\t+\t0\tgene_id \"L4\"; locus_tag \"L4\";")
    writeLines(gff, file.path(dir, "a.gff3")); writeLines(gtf, file.path(dir, "a.gtf"))
    writeLines(c("GeneID\tx", "L1\t1", "L2\t2", "LX\t3"), file.path(dir, "counts.txt"))
    writeLines(c("a\tMajority protein IDs", "1\tWP_1.1;CON__K;WP_2.1", "2\tWP_5.1;REV__Z"), file.path(dir, "pg.txt"))
    wd <- file.path(dir, "xl"); dir.create(wd)
    writeLines("<sst><t>WP_1.1</t><t>WP_2.22</t><t>WP_2.2</t><t>WP_9.1</t></sst>", file.path(wd, "sharedStrings.xml"))
    old <- setwd(dir); on.exit(setwd(old))
    utils::zip(file.path(dir, "dia.xlsx"), "xl/sharedStrings.xml", flags = "-q")
    list(gff = file.path(dir, "a.gff3"), gtf = file.path(dir, "a.gtf"), counts = file.path(dir, "counts.txt"),
         dia = file.path(dir, "dia.xlsx"), dda = file.path(dir, "pg.txt"))
}

test_that("T-CA-3: the V4 observation yields the 19 items of both tables for a strain, from real files through the package's parsers", {
    skip_if_not_installed("MultiScholaR")
    dir <- tempfile("v4-"); dir.create(dir)
    files <- counted_toy_annotation(dir)
    obs <- arms$k167V4Observed("B36", files)
    expect_length(obs, 19L)
    expect_identical(sum(grepl("^B36\\.", names(obs))), 19L)
    want <- c(gff_cds_rows = 4L, gff_cds_with_protein_id = 3L, gff_cds_without_protein_id = 1L, gff_distinct_protein_ids = 2L,
              gff_protein_ids_on_several_locus_tags = 1L, gff_locus_tags_with_protein = 3L, gtf_cds_rows = 4L, dia_distinct_wp = 3L,
              dia_wp_two_digit_version_tokens = 1L, dia_wp_resolved_to_gff = 2L, dia_wp_unresolved = 2L,
              dda_majority_accessions = 3L, dda_majority_resolved_to_gff = 1L, dda_majority_resolved_stripped = 1L,
              dda_majority_unresolved_ambiguous = 0L, dda_majority_unresolved = 1L, geneid_in_both = 2L,
              geneid_count_only = 1L, geneid_annotation_only = 2L)
    expect_identical(unname(obs), unname(want))
    expect_identical(sub("^B36\\.", "", names(obs)), names(want))
    # the real tables name exactly these 19 items per strain, 76 in all
    kit <- k167Dir()
    t1 <- utils::read.delim(file.path(kit, "expected-v4.tsv"), colClasses = "character")
    t2 <- utils::read.delim(file.path(kit, "v4-retrieval", "expected-v4b.tsv"), colClasses = "character")
    items <- c(t1$item, t2$item)
    expect_identical(length(items), 76L)
    expect_false(anyDuplicated(items) > 0L)
    expect_setequal(items[startsWith(items, "B36.")], names(obs))
})

counted_toy_map <- function(n = 30L) {
    data.frame(strain_accession = sprintf("WP_%03d.1", seq_len(n)), reference_accession = sprintf("P%05d", seq_len(n)),
               reference_accession_used = sprintf("P%05d", seq_len(n)), map_status = "one_to_one",
               pident = rep(c(95, 75, 40), length.out = n), reference_locus = sprintf("R%03d", seq_len(n)),
               reference_gene = rep(c("a", "b"), length.out = n), stringsAsFactors = FALSE)
}

test_that("T-CA-4: the V9 cell text carries the share, the shuffled control and all 20 deletion values; unjoined pairs are counted", {
    skip_if_not_installed("MultiScholaR")
    dir <- tempfile("v9-"); dir.create(dir)
    n <- 30L
    sg <- c("##gff-version 3", sprintf("chr1\tx\tCDS\t%d\t%d\t.\t+\t0\tID=c%d;locus_tag=S%03d;protein_id=WP_%03d.1;gene=%s",
                                      100L * seq_len(n), 100L * seq_len(n) + 50L, seq_len(n), seq_len(n), seq_len(n), rep(c("a", "b"), length.out = n)))
    rg <- c("##gff-version 3", sprintf("chr1\tx\tCDS\t%d\t%d\t.\t+\t0\tID=r%d;locus_tag=R%03d", 100L * seq_len(n), 100L * seq_len(n) + 50L,
                                      seq_len(n), seq_len(n)))
    writeLines(sg, file.path(dir, "s.gff")); writeLines(rg, file.path(dir, "r.gff"))
    m <- counted_toy_map(n)
    m$reference_locus[[3L]] <- "NOT_IN_GENOME"
    arms$k167Map <- function(...) list(mapping = m)
    arms$k167ReferenceList <- function(...) list()
    inputs <- list(files = list(strain = "unused", geo_gff = file.path(dir, "s.gff"), genome_gff = file.path(dir, "r.gff")))
    text <- arms$k167CntV9("v9_B36", inputs)
    f <- strsplit(strsplit(text, ";")[[1L]], "=")
    f <- stats::setNames(vapply(f, `[`, "", 2L), vapply(f, `[`, "", 1L))
    expect_identical(f[["unjoined"]], "1")
    expect_identical(f[["pairs"]], "29")
    expect_true(all(sprintf("del_%02d", 1:20) %in% names(f)))
    expect_false(anyNA(as.numeric(f[sprintf("del_%02d", 1:20)])))
    expect_gt(as.numeric(f[["share"]]), 0.99)               # identical gene order on both sides: every pair is supported
    expect_true(all(c("control", "identity_ge90", "v9b_equal", "v9b_n") %in% names(f)))
    # K167D-21: the pair lists travel in the text and agree with the cell's own counts
    n_list <- function(x) if (!is.na(x) && nzchar(x)) length(strsplit(x, ",", fixed = TRUE)[[1L]]) else 0L
    expect_identical(n_list(f[["unsupported"]]), as.integer(f[["primary"]]) - as.integer(f[["supported"]]))
    expect_identical(n_list(f[["v9b_diff"]]), as.integer(f[["v9b_n"]]) - as.integer(f[["v9b_equal"]]))
    expect_true(nzchar(f[["decision_sha256"]]))
    expect_identical(arms$k167PackList(c("a", "b:c"), c("x;y", "z")), "a:x_y,b_c:z")
    expect_identical(arms$k167PackList(character(), character()), "")
    expect_identical(arms$k167PackList("a\"b", "c"), "a_b:c")                      # K167D-23: a quote would make read.delim drop the cell's row
})

test_that("T-CA-5: the V6 cell text carries the six V7 fields; the Linux V7 lines render from it", {
    skip_if_not_installed("MultiScholaR")
    arms$k167Map <- function(...) list(mapping = counted_toy_map(10L)[, c("strain_accession", "reference_accession", "map_status",
                                                                         "reference_accession_used")])
    arms$k167MapTantan <- arms$k167Map
    arms$k167ReferenceList <- function(...) list()
    text <- arms$k167CntV6("v6_B36_map_t4", list(files = list(strain = "unused")))
    f <- strsplit(strsplit(text, ";")[[1L]], "=")
    nm <- vapply(f, `[`, "", 1L)
    expect_true(all(c("primary", "rows", "decision_sha256", "full_sha256", "status_counts", "cpu_model", "avx512f") %in% nm))
    expect_false(grepl("[[:space:]]", text))
})

test_that("T-CA-6: the V5 arm reads the DIA sheet's Name and Uniprot columns and counts same and different partners against the authors' UniParc reference", {
    skip_if_not_installed("MultiScholaR")
    skip_if_not_installed("openxlsx")
    dir <- tempfile("v5-"); dir.create(dir)
    n <- 20L
    sheet <- data.frame(Protein = sprintf("x|WP_%03d.1", seq_len(n)), Name = sprintf("WP_%03d.1", seq_len(n)),
                        Uniprot = c(sprintf("A%05d", seq_len(n - 2L)), NA, NA), stringsAsFactors = FALSE)
    sheet$Uniprot[4:6] <- c("sp|A00004|X_KLEPN", " A00005 ", "A00006-2")      # F3's normalisation: prefix, padding, isoform (K167D-17)
    xl <- file.path(dir, "r.xlsx")
    openxlsx::write.xlsx(list(AllProteinsNorm = sheet, `Comp 1` = sheet[1:3, ]), xl)
    writeLines(c(">UPI0000000001 status=active", "MKTAYIAKQR", ">UPI0000000002 status=active", "MKTAYIAKQRQ"), file.path(dir, "auth.fasta"))
    writeLines(c("strain\taccession\tuniprotkb_status\tupi\trelease",
                 sprintf("KPC2\tA%05d\tactive\tUPI%010d\t2026_04", seq_len(n - 2L), seq_len(n - 2L)),
                 "BPH2900\tA00001\tactive\tUPI0000000099\t2026_04"), file.path(dir, "upi.tsv"))
    m <- data.frame(strain_accession = sprintf("WP_%03d.1", seq_len(n)), reference_accession = NA_character_,
                    reference_accession_used = sprintf("UPI%010d", seq_len(n)), map_status = "one_to_one", stringsAsFactors = FALSE)
    m$reference_accession_used[1:3] <- sprintf("UPI%010d", 900L + 1:3)           # three different partners
    arms$k167Map <- function(...) list(mapping = m)
    arms$k167V5Reference <- function(...) list()
    text <- arms$k167CntV5("v5_KPC2", list(files = list(dia = xl, authors = file.path(dir, "auth.fasta"), accession_upi = file.path(dir, "upi.tsv"))))
    f <- strsplit(strsplit(text, ";")[[1L]], "=")
    f <- stats::setNames(vapply(f, `[`, "", 2L), vapply(f, `[`, "", 1L))
    expect_identical(f[["primary"]], "18")                    # the population is the rows with an authors' hit
    expect_identical(f[["cat_different_partner"]], "3")
    expect_identical(f[["cat_same_partner"]], "15")
    expect_identical(f[["workbook_rows"]], "20")
    expect_identical(f[["evaluable"]], "1")
    expect_identical(length(strsplit(f[["protein_categories"]], ",", fixed = TRUE)[[1L]]), 18L)   # K167D-21: every protein's category
    expect_identical(arms$k167CheckRoles("v5_KPC2")[["authors"]], "authors_UP000001734_uniparc")
    expect_false("authors" %in% names(arms$k167CheckRoles("v5_B36")))
})
