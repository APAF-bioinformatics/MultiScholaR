# KIT-434 (a): simulated twin of the tmt_tech unit (harness only; no package code).
# Writes what the kit-162 preparation writes for the real unit: the 15 per-injection roll-up tables (one per mixture and
# injection, the importer's layout), their zip, the design, six truth tables, the baseline input, a search FASTA and a
# record of the draw (seed, parameters, sha256 of every output). The truth model is declared in tickets/kit/KIT-434.md.
# Usage: source this file; env <- twinPrepEnv(); sim <- twinSimulate(seed, params, layout); twinWrite(sim, out_dir, env, params).

TWIN_CHANNELS <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")
TWIN_FMOL <- c(L1 = 500, L0667 = 333, L05 = 250, L0125 = 62.5, Norm = (500 + 333 + 250 + 62.5) / 4)   # Norm: equal mix of the four levels
TWIN_REF_FMOL <- 250                       # mu of a UPS feature is its log2 abundance at 250 fmol
TWIN_N_MIX <- 5L; TWIN_N_INJ <- 3L
TWIN_ASSUMED <- list(loading_sd = 0.3, share_loaded = 0.5)   # assumed, not from the real data (declared in the ticket)

#' The kit-162 preparation's functions (writeTmtUnit, plexTable, truth helpers), loaded the way the runner loads it
twinPrepEnv <- function(prepare = "docs/qa/workflow-execution/kit/kit-162/prepare.R") {
    if (requireNamespace("msrval", quietly = TRUE)) msrval::valTicketEnv(prepare)
    else { e <- new.env(parent = globalenv()); sys.source(prepare, e); e }
}

twinReadParams <- function(path) {
    t <- utils::read.delim(path, stringsAsFactors = FALSE)
    p <- stats::setNames(as.list(as.numeric(t$value)), t$parameter)
    for (k in names(TWIN_ASSUMED)) if (is.null(p[[k]])) p[[k]] <- TWIN_ASSUMED[[k]]
    p
}

twinReadLayout <- function(path) utils::read.delim(path, colClasses = c(mixture = "integer", channel = "character", group = "character"))

#' Condition per (mixture, channel): channels 126 and 131 are Norm; the eight others carry each level twice, rotated by mixture
twinDefaultLayout <- function() {
    lev <- rep(c("L0125", "L05", "L0667", "L1"), 2L)
    do.call(rbind, lapply(seq_len(TWIN_N_MIX), \(m) data.frame(
        mixture = m, channel = TWIN_CHANNELS,
        group = c("Norm", lev[((seq_along(lev) - 1L + (m - 1L)) %% 8L) + 1L], "Norm"), stringsAsFactors = FALSE)))
}

#' One simulated data set: a features x 150 matrix of log2 abundances (NA = missing) and its column table
#' log2 y = mu_f + a_f(level) + b_f B_m + g_fm + u_fmc + o_(m,inj,c) + e_(f,m,inj,c)  (truth model of the ticket)
twinSimulate <- function(seed, p, layout) {
    stopifnot(nrow(layout) == TWIN_N_MIX * length(TWIN_CHANNELS))
    cols <- do.call(rbind, lapply(seq_len(TWIN_N_MIX), \(m) do.call(rbind, lapply(seq_len(TWIN_N_INJ), \(r) {
        l <- layout[layout$mixture == m, ][match(TWIN_CHANNELS, layout$channel[layout$mixture == m]), ]
        data.frame(mixture = m, injection = r, channel = TWIN_CHANNELS, ch = seq_along(TWIN_CHANNELS), group = l$group, stringsAsFactors = FALSE)
    }))))
    nh <- as.integer(p$n_hela); nu <- as.integer(p$n_ups); n <- nh + nu
    sim <- withr::with_seed(as.integer(seed), {
        ups <- c(rep(FALSE, nh), rep(TRUE, nu))
        acc <- c(sprintf("P%05d", seq_len(nh)), sprintf("Q%05dups", seq_len(nu)))
        mu <- numeric(n)
        mu[!ups] <- stats::rnorm(nh, p$mu_hela_mean, p$mu_hela_sd)
        if (nu) mu[ups] <- stats::rnorm(nu, p$mu_ups_mean, p$mu_ups_sd)
        b <- stats::rnorm(n, 1, p$loading_sd)
        sd_B <- sqrt(p$share_loaded) * p$sd_mix / sqrt(1 + p$loading_sd^2)
        sd_g <- sqrt(1 - p$share_loaded) * p$sd_mix
        B <- stats::rnorm(TWIN_N_MIX, 0, sd_B)
        g <- matrix(stats::rnorm(n * TWIN_N_MIX, 0, sd_g), n, TWIN_N_MIX)
        u <- array(stats::rnorm(n * TWIN_N_MIX * length(TWIN_CHANNELS), 0, p$sd_u), c(n, TWIN_N_MIX, length(TWIN_CHANNELS)))
        o <- array(stats::rnorm(TWIN_N_MIX * TWIN_N_INJ * length(TWIN_CHANNELS), 0, p$sd_sample), c(TWIN_N_MIX, TWIN_N_INJ, length(TWIN_CHANNELS)))
        e <- matrix(stats::rnorm(n * nrow(cols), 0, p$sd_e), n, nrow(cols))
        y <- matrix(0, n, nrow(cols))
        for (k in seq_len(nrow(cols))) {
            m <- cols$mixture[[k]]; r <- cols$injection[[k]]; ch <- cols$ch[[k]]
            a <- ifelse(ups, log2(TWIN_FMOL[[cols$group[[k]]]] / TWIN_REF_FMOL), 0)
            y[, k] <- mu + a + b * B[[m]] + g[, m] + u[, m, ch] + o[m, r, ch] + e[, k]
        }
        pair <- matrix(stats::runif(n * TWIN_N_MIX * TWIN_N_INJ) < p$p_pair_missing, n, TWIN_N_MIX * TWIN_N_INJ)
        cell <- matrix(stats::runif(n * nrow(cols)) < p$p_cell_missing, n, nrow(cols))
        pair_of_col <- (cols$mixture - 1L) * TWIN_N_INJ + cols$injection
        y[pair[, pair_of_col] | cell] <- NA
        list(y = y, acc = acc, ups = ups)
    })
    c(sim, list(cols = cols, seed = as.integer(seed), n_features = n))
}

#' Parameters back from a data set (the estimator used both for the real unit and for the recovery check).
#' Rows `null_rows` only (no spiked level effect). Removes the mixture mean per feature, then the sample offset (median over
#' features), pools the injection variance within (mixture, channel), takes the channel variance between channels within
#' a mixture net of sd_e^2/3, and the mixture variance of the mixture means net of their noise.
twinEstimate <- function(y, cols, null_rows) {
    Y <- y[null_rows, , drop = FALSE]
    mm <- vapply(seq_len(TWIN_N_MIX), \(m) rowMeans(Y[, cols$mixture == m, drop = FALSE], na.rm = TRUE), numeric(nrow(Y)))
    D <- Y - mm[, cols$mixture, drop = FALSE]
    o <- apply(D, 2L, stats::median, na.rm = TRUE)
    D2 <- sweep(D, 2L, o)
    trips <- split(seq_len(nrow(cols)), paste(cols$mixture, cols$ch))
    wv <- vapply(trips, \(ix) apply(D2[, ix, drop = FALSE], 1L, stats::var), numeric(nrow(Y)))
    sd_e2 <- mean(wv, na.rm = TRUE)
    yb <- vapply(trips, \(ix) rowMeans(D2[, ix, drop = FALSE]), numeric(nrow(Y)))      # NA when an injection is missing
    mix_of <- as.integer(sub(" .*", "", names(trips)))
    bv <- vapply(seq_len(TWIN_N_MIX), \(m) {
        z <- yb[, mix_of == m, drop = FALSE]
        v <- apply(z, 1L, \(r) if (sum(!is.na(r)) >= 5L) stats::var(r, na.rm = TRUE) else NA_real_)
        mean(v, na.rm = TRUE)
    }, numeric(1L))
    sd_u2 <- max(0, mean(bv) - sd_e2 / 3)
    Yo <- sweep(Y, 2L, o)
    MM <- vapply(seq_len(TWIN_N_MIX), \(m) rowMeans(Yo[, cols$mixture == m, drop = FALSE], na.rm = TRUE), numeric(nrow(Y)))
    sd_mix2 <- max(0, mean(apply(MM, 1L, stats::var), na.rm = TRUE) - (sd_u2 / length(TWIN_CHANNELS) + sd_e2 / nrow(cols) * TWIN_N_MIX))
    list(sd_e = sqrt(sd_e2), sd_u = sqrt(sd_u2), sd_sample = stats::sd(o), sd_mix = sqrt(sd_mix2),
         rho = sd_u2 / (sd_u2 + sd_e2))
}

twinTruth <- function(sim, env) {
    stats::setNames(lapply(env$CONTRASTS, \(contrast) data.frame(
        key = sim$acc, class = ifelse(sim$ups, "changed", "null"),
        expected = ifelse(sim$ups, env$contrastTheta(contrast), 0), truth_status = "scored", reason = NA_character_,
        ups = sim$ups, unique_marker = sim$ups, unique_rule = sim$ups, unique_fasta = sim$ups, accuracy_positive = sim$ups,
        stringsAsFactors = FALSE)), env$CONTRASTS)
}

#' Write one data set; returns list(unit, truth, record, dir). Same seed, same parameters: identical tables, design and truth.
twinWrite <- function(sim, out_dir, env, p) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    tables <- list()
    for (m in seq_len(TWIN_N_MIX)) for (r in seq_len(TWIN_N_INJ)) {
        k <- which(sim$cols$mixture == m & sim$cols$injection == r)
        k <- k[order(sim$cols$ch[k])]
        mat <- 2^sim$y[, k, drop = FALSE]; rownames(mat) <- sim$acc
        mat <- mat[rowSums(!is.na(mat)) > 0L, , drop = FALSE]
        tables[[sprintf("mixture%d_run%d", m, r)]] <- env$plexTable(mat)
    }
    annotation <- data.frame(mixture = sim$cols$mixture, run = sim$cols$injection, channel = sim$cols$channel,
                             group = sim$cols$group, stringsAsFactors = FALSE)
    fasta <- file.path(out_dir, "search.fasta")
    writeLines(unlist(lapply(seq_along(sim$acc), \(i) c(
        sprintf(">sp|%s|%s_SIM Simulated protein %d OS=Homo sapiens OX=9606 GN=SIM%d PE=1 SV=1", sim$acc[[i]], sub("ups$", "", sim$acc[[i]]), i, i),
        "MSIMULATEDSEQUENCEKRSTVWYACDEFGHIL"))), fasta)
    unit <- env$writeTmtUnit("tmt_tech-sim", "tmt_tech_sim", list(tables = tables), annotation, seq_len(TWIN_N_MIX), out_dir,
                             fasta, sim$acc, per_injection = TRUE)
    tdir <- file.path(out_dir, "tmt_tech_sim", "tmt_tech-sim", "rollup")
    fs <- list.files(tdir, "[.]tsv$", full.names = TRUE)
    Sys.setFileTime(fs, as.POSIXct("2026-01-01", tz = "UTC"))              # a zip that is byte-identical for equal tables
    unlink(unit$files$search_results)
    zip::zipr(unit$files$search_results, files = basename(fs), root = tdir, mode = "cherry-pick")
    truth <- twinTruth(sim, env)
    tr_dir <- file.path(out_dir, "truth"); dir.create(tr_dir, showWarnings = FALSE)
    for (nm in names(truth)) env$writeTsv(truth[[nm]], file.path(tr_dir, paste0(nm, ".tsv")))
    files <- c(fs, unit$design_path, unit$files$baseline_quant, fasta, unit$files$search_results,
               list.files(tr_dir, full.names = TRUE))
    record <- list(seed = sim$seed, parameters = p, n_features = sim$n_features, n_ups = sum(sim$ups),
                   sha256 = stats::setNames(vapply(files, \(f) digest::digest(file = f, algo = "sha256"), ""), basename(files)))
    jsonlite::write_json(record, file.path(out_dir, "draw-record.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
    list(unit = unit, truth = truth, record = record, dir = out_dir)
}
