# KIT-167 B1: the V8 construction generator (section 6.4). Pure R, no engine. For a reference R
# and a seed it builds a main construction (classes a, b, g, c, d, e, f and the divergence of each
# protein) and a disjoint construction (R split in halves H1 and H2; S = H1 at 2 percent, R' = H2).
# Functions are named k167*; the script is pinned by the declaration's `code` block.

K167_AA <- strsplit("ARNDCQEGHILKMFPSTWYV", "")[[1L]]
# BLOSUM62 background frequencies (the matrix file's), normalised: the inserted residues' source and
# the weights of the conditional substitution below. A committed constant, hashed with this file.
K167_BACKGROUND <- c(A = 0.0742, R = 0.0516, N = 0.0446, D = 0.0536, C = 0.0252, Q = 0.0344,
                     E = 0.0543, G = 0.0742, H = 0.0263, I = 0.0675, L = 0.0990, K = 0.0581,
                     M = 0.0250, F = 0.0471, P = 0.0386, S = 0.0572, T = 0.0509, W = 0.0132,
                     Y = 0.0325, V = 0.0729)
K167_RATES <- c(0.02, 0.05, 0.10, 0.20)
K167_INDEL_PROBABILITY <- 0.2
K167_DISJOINT_OFFSET <- 5000000L

#' The substitution table: row = original residue, columns = P(new | original), new != original,
#' proportional to q(new) * 2^(S(original, new) / 2) with S the BLOSUM62 score
#' @noRd
k167Tables <- function() {
    env <- new.env()
    utils::data("BLOSUM62", package = "Biostrings", envir = env)
    s <- env$BLOSUM62[K167_AA, K167_AA]
    bg <- K167_BACKGROUND[K167_AA] / sum(K167_BACKGROUND)
    cond <- t(vapply(K167_AA, function(a) {
        w <- bg * 2^(s[a, ] / 2)
        w[[a]] <- 0
        w / sum(w)
    }, numeric(length(K167_AA))))
    dimnames(cond) <- list(K167_AA, K167_AA)
    list(conditional = cond, background = bg)
}

#' A truth class: `<kind>|r<rate percent, two digits>|i<0 or 1>|<source>` for a protein with a divergence
#' (K167M-01: the rate and the indel are in the class, so `valBlindTruth` blinds them with it), else
#' `<kind>|<source>`
#' @noRd
k167ClassOf <- function(kind, source, rate = NA_real_, indel = NA) {
    rate <- rep_len(rate, length(kind))
    indel <- rep_len(indel, length(kind))
    out <- paste0(kind, "|", source)
    has <- !is.na(rate) & !is.na(indel)
    out[has] <- sprintf("%s|r%02d|i%d|%s", kind[has], as.integer(round(100 * rate[has])),
                        as.integer(indel[has]), source[has])
    out
}

#' Run code under a seed and restore the caller's random state
#' @noRd
k167WithSeed <- function(seed, code) {
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv())
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    force(code)
}

#' Seed of a construction: 20261123 + 10 * reference index + j (j = 1..5 counted, 0 the lifecycle's)
#' @noRd
k167ConstructionSeed <- function(ref_index, j) 20261123L + 10L * as.integer(ref_index) + as.integer(j)

#' Read a UniProt FASTA: accession (second field) and sequence
#' @noRd
k167ReadFasta <- function(path) {
    lines <- readLines(path, warn = FALSE)
    head <- grepl("^>", lines)
    id <- cumsum(head)
    header <- lines[head]
    seq <- vapply(split(lines[!head], id[!head]), paste, "", collapse = "")
    acc <- sub("^>(sp|tr)\\|([^|]+)\\|.*$", "\\2", header)
    data.frame(accession = acc, sequence = unname(seq[as.character(seq_along(header))]),
               stringsAsFactors = FALSE)
}

#' Members of R's identical and contained groups (V1's groups-v1.tsv, computed without the engine)
#'
#' Identical: equal sequences. Contained: protein p is a substring of a longer q and covers at least
#' `coverage` of q's length (so q's alignment to p reaches the bilateral coverage setting).
#' @param proteins data.frame(accession, sequence).
#' @return data.frame(accession, group, kind) of the members.
#' @noRd
k167Groups <- function(proteins, coverage = 0.8) {
    seq <- proteins$sequence
    acc <- proteins$accession
    len <- nchar(seq)
    out <- list()
    dup <- duplicated(seq) | duplicated(seq, fromLast = TRUE)
    if (any(dup)) {
        gid <- paste0("I", match(seq[dup], unique(seq[dup])))
        out[[1L]] <- data.frame(accession = acc[dup], group = gid, kind = "identical", stringsAsFactors = FALSE)
    }
    order_len <- order(len)
    for (i in seq_along(seq)) {
        cand <- which(len > len[[i]] & len[[i]] >= coverage * len)
        if (!length(cand)) next
        hit <- cand[grepl(seq[[i]], seq[cand], fixed = TRUE)]
        if (!length(hit)) next
        out[[length(out) + 1L]] <- data.frame(accession = c(acc[[i]], acc[hit]),
                                              group = paste0("C", acc[[i]]), kind = "contained",
                                              stringsAsFactors = FALSE)
    }
    if (!length(out)) return(data.frame(accession = character(), group = character(), kind = character()))
    all <- do.call(rbind, out)
    all[!duplicated(all$accession), , drop = FALSE]
}

#' One substituted residue, from the BLOSUM62 conditional distribution (uniform for X, U, ...)
#' @noRd
k167Substitute <- function(a, tables) {
    p <- if (a %in% K167_AA) tables$conditional[a, ] else rep(1 / length(K167_AA), length(K167_AA))
    sample(K167_AA, 1L, prob = p)
}

#' Mutate a sequence: round(rate * L) distinct positions substituted; with `indel`, one deletion and
#' one insertion of 1 to 10 residues at random positions
#' @noRd
k167Mutate <- function(sequence, rate, indel, tables) {
    chars <- strsplit(sequence, "")[[1L]]
    n <- length(chars)
    k <- as.integer(round(rate * n))
    if (k > 0L) {
        pos <- sample.int(n, k)
        for (i in pos) chars[[i]] <- k167Substitute(chars[[i]], tables)
    }
    if (isTRUE(indel)) {
        del <- sample.int(10L, 1L)
        start <- sample.int(length(chars) - del + 1L, 1L)
        chars <- chars[-(start:(start + del - 1L))]
        ins <- sample.int(10L, 1L)
        at <- sample.int(length(chars) + 1L, 1L) - 1L
        chars <- append(chars, sample(K167_AA, ins, replace = TRUE, prob = tables$background), after = at)
    }
    paste(chars, collapse = "")
}

#' Fusion pairs: consecutive entries of R (both in `pool`) whose parts are 30 to 70 percent of the fused length
#' @noRd
k167FusionPairs <- function(R, pool, n_d) {
    len <- nchar(R$sequence)
    i <- seq_len(nrow(R) - 1L)
    ok <- R$accession[i] %in% pool & R$accession[i + 1L] %in% pool
    frac <- len[i] / (len[i] + len[i + 1L])
    cand <- i[ok & frac >= 0.3 & frac <= 0.7]
    cand <- cand[sample.int(length(cand))]
    chosen <- integer()
    for (c1 in cand) {
        if (length(chosen) >= n_d) break
        if (!any(abs(chosen - c1) < 2L)) chosen <- c(chosen, c1)
    }
    if (length(chosen) < n_d) stop(sprintf("only %d of %d fusion pairs available", length(chosen), n_d), call. = FALSE)
    cbind(R$accession[chosen], R$accession[chosen + 1L])
}

#' One construction of a reference
#'
#' @param reference data.frame(accession, sequence): R.
#' @param seed The construction's seed.
#' @param kind `main` or `disjoint`.
#' @param groups k167Groups(): members of identical and contained groups (carried, outside every estimand).
#' @param min_length Proteins under this length are left out.
#' @param n_c,n_d,n_e,n_f Sizes of classes (c) to (f).
#' @return list(strain, reference, truth, removed, kind, seed). `truth` has one row per strain
#'   entry: key, class (`k167ClassOf()`: `<kind>|r<rate>|i<indel>|<source>`, `<kind>|<source>` for
#'   fusions and the disjoint construction), expected (NA), truth_status, reason, kind, source, rate,
#'   indel, expected_status. In the disjoint construction a member of an identical or contained
#'   group is kind `grp` (excluded, outside E8h; K167M-02).
#' @noRd
k167Construct <- function(reference, seed, kind = c("main", "disjoint"), groups = NULL, min_length = 30L,
                          n_c = 50L, n_d = 25L, n_e = 25L, n_f = 25L, tables = k167Tables()) {
    kind <- match.arg(kind)
    R <- reference[nchar(reference$sequence) >= min_length, c("accession", "sequence"), drop = FALSE]
    rownames(R) <- NULL
    n <- nrow(R)
    grp <- if (is.null(groups)) character() else intersect(groups$accession, R$accession)
    prefix <- if (kind == "main") "M" else "D"
    if (kind == "disjoint") {
        return(k167WithSeed(as.integer(seed) + K167_DISJOINT_OFFSET, {
            h1 <- sort(sample.int(n, ceiling(n / 2)))
            S <- R[h1, , drop = FALSE]
            seqs <- vapply(S$sequence, k167Mutate, "", rate = 0.02, indel = FALSE, tables = tables, USE.NAMES = FALSE)
            ord <- sample.int(nrow(S))
            ids <- sprintf("%s%06d", prefix, seq_along(ord))
            src <- S$accession[ord]
            kinds <- ifelse(src %in% grp, "grp", "h1")
            truth <- data.frame(key = ids, class = paste0(kinds, "|", src), expected = NA_real_,
                                truth_status = ifelse(kinds == "grp", "excluded", "scored"),
                                reason = ifelse(kinds == "grp", "member of an identical or contained group",
                                                NA_character_), kind = kinds,
                                source = src, rate = 0.02, indel = FALSE,
                                expected_status = "none", stringsAsFactors = FALSE)
            list(strain = data.frame(id = ids, sequence = seqs[ord], stringsAsFactors = FALSE),
                 reference = R[-h1, , drop = FALSE], truth = truth,
                 removed = data.frame(accession = character(), class = character()), kind = kind, seed = seed)
        }))
    }
    k167WithSeed(as.integer(seed), {
        free <- setdiff(R$accession, grp)
        n_b <- as.integer(round(0.1 * n))
        b <- sample(free, n_b)
        g <- sample(setdiff(free, b), n_b)
        a_set <- setdiff(free, c(b, g))
        seqlen <- stats::setNames(nchar(R$sequence), R$accession)
        long_a <- a_set[seqlen[a_set] >= 100L]
        c_set <- sample(long_a, n_c)
        pool <- setdiff(long_a, c_set)
        fus <- k167FusionPairs(R, pool, n_d)
        pool <- setdiff(pool, as.vector(fus))
        e_set <- sample(pool, n_e)
        f_set <- sample(setdiff(pool, e_set), n_f)
        rate_all <- stats::setNames(sample(K167_RATES, n, replace = TRUE), R$accession)
        indel_all <- stats::setNames(stats::runif(n) < K167_INDEL_PROBABILITY, R$accession)
        mseq <- stats::setNames(vector("character", n), R$accession)
        for (i in seq_len(n)) {
            a <- R$accession[[i]]
            if (a %in% g) next
            mseq[[a]] <- k167Mutate(R$sequence[[i]], rate_all[[a]], indel_all[[a]], tables)
        }
        rows <- list()
        add <- function(sequence, kind, source, rate, indel, status, expected_status, reason = NA_character_) {
            rows[[length(rows) + 1L]] <<- data.frame(sequence = sequence, kind = kind, source = source,
                                                      rate = rate, indel = indel, truth_status = status,
                                                      expected_status = expected_status, reason = reason,
                                                      stringsAsFactors = FALSE)
        }
        fused <- as.vector(fus)
        for (a in R$accession) {
            if (a %in% g || a %in% fused) next
            r <- rate_all[[a]]
            ind <- indel_all[[a]]
            if (a %in% grp) {
                add(mseq[[a]], "grp", a, r, ind, "excluded", "none", "member of an identical or contained group")
            } else if (a %in% b) {
                add(mseq[[a]], "b", a, r, ind, "scored", "not_one_to_one")
            } else if (a %in% e_set) {
                cut <- as.integer(round(stats::runif(1L, 0.3, 0.7) * nchar(mseq[[a]])))
                add(substr(mseq[[a]], 1L, cut), "e", a, r, ind, "scored", "below_threshold")
                add(substr(mseq[[a]], cut + 1L, nchar(mseq[[a]])), "e", a, r, ind, "scored", "below_threshold")
            } else if (a %in% f_set) {
                add(substr(mseq[[a]], 1L, as.integer(round(0.6 * nchar(mseq[[a]])))), "f", a, r, ind, "scored",
                    "below_threshold")
            } else if (a %in% c_set) {
                add(mseq[[a]], "c_orig", a, r, ind, "scored", "one_to_one")
                add(k167Mutate(mseq[[a]], 0.05, FALSE, tables), "c_copy", a, 0.05, FALSE, "scored", "many_to_one")
            } else {
                add(mseq[[a]], "a", a, r, ind, "scored", "one_to_one")
            }
        }
        for (i in seq_len(nrow(fus))) {
            add(paste0(mseq[[fus[i, 1L]]], mseq[[fus[i, 2L]]]), "d", paste(fus[i, ], collapse = ";"), NA_real_,
                NA, "scored", "below_threshold")
        }
        all <- do.call(rbind, rows)
        ord <- sample.int(nrow(all))
        all <- all[ord, , drop = FALSE]
        ids <- sprintf("%s%06d", prefix, seq_len(nrow(all)))
        truth <- data.frame(key = ids, class = k167ClassOf(all$kind, all$source, all$rate, all$indel),
                            expected = NA_real_,
                            truth_status = all$truth_status, reason = all$reason, kind = all$kind,
                            source = all$source, rate = all$rate, indel = all$indel,
                            expected_status = all$expected_status, stringsAsFactors = FALSE)
        list(strain = data.frame(id = ids, sequence = all$sequence, stringsAsFactors = FALSE),
             reference = R[!R$accession %in% b, , drop = FALSE], truth = truth,
             removed = data.frame(accession = c(b, g), class = rep(c("b", "g"), c(length(b), length(g))),
                                  stringsAsFactors = FALSE),
             kind = kind, seed = seed)
    })
}

#' The four references in the order of their seeds (`k167ConstructionSeed(ref_index, j)`; SF370 is index 4,
#' so seed 0 there is 20261163, the lifecycle seed). K167M-10.
K167_V8_REFERENCES <- c("UP000000625", "UP000008816", "UP000000265", "UP000000750")
K167_V8_KINDS <- c("main", "disjoint")

#' Unit id of a construction: `<UPID>_s<j>_<kind>`
k167UnitId <- function(upid, j, kind) sprintf("%s_s%d_%s", upid, as.integer(j), kind)

#' The counted units table of V8: seeds 1 to 5 of each reference, main and disjoint (40 rows). Seed 0 of
#' SF370 is never listed (the counted phase runs every unit of the table, so a lifecycle unit in it would be
#' counted; K167M-10). Columns `unit`, `unit_role`, plus `reference`, `seed_index`, `kind` for the arm.
k167CountedUnits <- function() {
    g <- expand.grid(kind = K167_V8_KINDS, j = 1:5, reference = K167_V8_REFERENCES, stringsAsFactors = FALSE)
    g <- g[order(match(g$reference, K167_V8_REFERENCES), g$j, match(g$kind, K167_V8_KINDS)), ]
    data.frame(unit = k167UnitId(g$reference, g$j, g$kind), unit_role = "independent", reference = g$reference,
               seed_index = g$j, kind = g$kind, stringsAsFactors = FALSE, row.names = NULL)
}

#' The lifecycle units of V8: the sixth SF370 seed (index 0), main and disjoint; never counted.
k167LifecycleUnits <- function() {
    data.frame(unit = k167UnitId("UP000000750", 0L, K167_V8_KINDS), unit_role = "independent",
               reference = "UP000000750", seed_index = 0L, kind = K167_V8_KINDS, stringsAsFactors = FALSE)
}

K167_CONSTRUCTION_FILES <- c(strain = "{reference}_s{seed}_{kind}.strain.faa",
                             reference = "{reference}_s{seed}_{kind}.reference.faa",
                             truth = "{reference}_s{seed}_{kind}.truth.tsv",
                             removed = "{reference}_s{seed}_{kind}.removed.tsv")

#' File names of a construction from the `{reference}`, `{seed}` and `{kind}` placeholders
k167ConstructionFileNames <- function(upid, j, kind) {
    vapply(K167_CONSTRUCTION_FILES, function(f) {
        f <- sub("{reference}", upid, f, fixed = TRUE)
        f <- sub("{seed}", as.character(as.integer(j)), f, fixed = TRUE)
        sub("{kind}", kind, f, fixed = TRUE)
    }, "")
}

#' The construction of a unit from the reference FASTA (shipped UniProt headers): the eligible proteins (30 residues
#' or more), their identical/contained groups, and `k167Construct()` at the unit's seed.
k167UnitConstruction <- function(reference_fasta, upid, j, kind) {
    ref <- k167ReadFasta(reference_fasta)
    elig <- ref[nchar(ref$sequence) >= 30L, , drop = FALSE]
    k167Construct(ref, seed = k167ConstructionSeed(match(upid, K167_V8_REFERENCES), j), kind = kind,
                  groups = k167Groups(elig))
}

#' A V8 unit's key: `<unit>|<raw key>` (the raw key `M000001`/`D000001` repeats across constructions; the harness's
#' key universe is global, so the arm and the truth carry the prefixed key and no two units can collide)
k167UnitKey <- function(unit, key) paste0(unit, "|", key)

#' A construction's truth table with the unit-prefixed keys (what the unit's `per_unit` truth function returns)
k167UnitTruth <- function(con, unit) {
    tr <- con$truth
    tr$key <- k167UnitKey(unit, tr$key)
    tr
}

#' The LF text of the four files of a construction (a UniProt-style reference FASTA, a plain-header strain
#' FASTA, the truth table, the removed list); these are the bytes the counted declaration hashes.
k167ConstructionText <- function(con) {
    tsv <- function(d) {
        out <- utils::capture.output(utils::write.table(d, sep = "\t", quote = FALSE, row.names = FALSE,
                                                         na = "NA", eol = "\n"))
        paste0(paste(out, collapse = "\n"), "\n")
    }
    list(strain = paste0(paste0(">", con$strain$id, "\n", con$strain$sequence, collapse = "\n"), "\n"),
         reference = paste0(paste0(">sp|", con$reference$accession, "|", con$reference$accession,
                                   "_K167 construction OS=K167 OX=0 PE=1 SV=1\n", con$reference$sequence,
                                   collapse = "\n"), "\n"),
         truth = tsv(con$truth), removed = tsv(con$removed))
}

k167Sha256Text <- function(text) digest::digest(charToRaw(enc2utf8(text)), algo = "sha256", serialize = FALSE)

#' The hash rows of a construction: `unit`, `role`, `file` (placeholders filled), `sha256`, `bytes`
k167ConstructionHashes <- function(con, upid, j, kind) {
    text <- k167ConstructionText(con)
    nm <- k167ConstructionFileNames(upid, j, kind)
    data.frame(unit = k167UnitId(upid, j, kind), role = names(text), file = unname(nm[names(text)]),
               sha256 = vapply(text, k167Sha256Text, ""), bytes = vapply(text, function(t) nchar(t, "bytes"), 1L),
               stringsAsFactors = FALSE, row.names = NULL)
}

#' The counted arm's check: regenerate in memory, compare the LF-byte hashes with the declaration's table
#' and stop before any mapping on a mismatch.
k167VerifyConstruction <- function(con, pinned, upid, j, kind) {
    now <- k167ConstructionHashes(con, upid, j, kind)
    want <- pinned[pinned$unit == now$unit[[1L]], , drop = FALSE]
    if (nrow(want) != nrow(now)) stop("no pinned hashes for unit ", now$unit[[1L]])
    bad <- now$role[now$sha256 != want$sha256[match(now$role, want$role)]]
    if (length(bad)) stop("construction hash mismatch for unit ", now$unit[[1L]], ": ", paste(bad, collapse = ", "))
    invisible(now)
}

#' Write a construction's four files (LF bytes); the returned table is the file hashes
#' (`k167ConstructionHashes`) the counted declaration carries
#' @noRd
k167WriteConstruction <- function(con, dir, upid, j, kind) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    text <- k167ConstructionText(con)
    h <- k167ConstructionHashes(con, upid, j, kind)
    for (i in seq_len(nrow(h))) {
        writeBin(charToRaw(text[[h$role[[i]]]]), file.path(dir, h$file[[i]]))
    }
    h
}
