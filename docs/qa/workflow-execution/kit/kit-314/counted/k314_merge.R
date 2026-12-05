args <- commandArgs(TRUE)
root <- args[[1]]
dirs <- Sys.glob(file.path(root, "run-tests-4751[12]*"))
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
info <- list(); runs <- list(); decl <- list(); rates <- list(); errs <- list(); datas <- list()
for (d in dirs) {
  st <- file.path(d, "scripts", "scripts.tsv"); if (!file.exists(st)) next
  s <- rd(st)
  outd <- file.path(d, "scripts", "1", "out")
  rf <- Sys.glob(file.path(outd, "s?-runs.tsv")); if (!length(rf)) next
  sim <- sub("-runs.tsv", "", basename(rf))
  meta <- readLines(file.path(outd, paste0(sim, "-runs.meta.txt")))
  cmd <- sub("^command: ", "", grep("^command:", meta, value = TRUE))
  commit <- sub("^commit: ", "", grep("^commit:", meta, value = TRUE))
  hashes <- grep("^KIT-314 base file sha256", meta, value = TRUE)
  differs <- grep("^script differs from commit|^changes under", meta, value = TRUE)
  x <- rd(rf); x$shard <- basename(d); runs[[d]] <- x
  decl[[d]] <- rd(file.path(outd, paste0("k314-declarations-", sim, ".tsv")))
  r <- rd(file.path(outd, paste0(sim, "-refusal-rates.tsv"))); r$shard <- basename(d); rates[[d]] <- r
  ef <- file.path(outd, paste0(sim, "-errors.tsv")); e <- if (file.exists(ef)) rd(ef) else data.frame(); if (nrow(e)) { e$sim <- sim; e$shard <- basename(d); errs[[d]] <- e }
  info[[d]] <- data.frame(shard = basename(d), sim = sim, exit = s$exit, status = s$status, seconds = s$seconds, commit = commit,
    first_run = min(x$run), last_run = max(x$run), rows = nrow(x), hashes_ok = length(hashes), differs = paste(differs, collapse = "|"), stringsAsFactors = FALSE)
}
info <- do.call(rbind, info); runs <- do.call(rbind, runs); decl <- do.call(rbind, decl); rates <- do.call(rbind, rates)
errs <- if (length(errs)) do.call(rbind, errs) else data.frame()
cat("shards read:", nrow(info), " exit!=0:", sum(info$exit != 0), " status!=ok:", sum(info$status != "ok"), " commits:", paste(unique(info$commit), collapse = ","), "\n")
cat("script seconds total core-h (4 cores):", round(sum(info$seconds) * 4 / 3600, 2), "\n")
print(aggregate(cbind(first_run, last_run, rows) ~ sim, info, function(v) c(min(v), max(v)))[, c(1)])
for (s in unique(info$sim)) { i <- info[info$sim == s, ]; cat(s, "shards", nrow(i), "run range", min(i$first_run), max(i$last_run), "rows", sum(i$rows), "differs:", paste(unique(i$differs), collapse = ";"), "\n") }
write.table(info, file.path(root, "k314-counted-shards.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# merged outputs
outdir <- file.path(root, "k314-counted-merged"); dir.create(outdir, showWarnings = FALSE)
runs$sim <- sub("-.*", "", ave(runs$shard, runs$shard, FUN = function(v) v))
runs$sim <- info$sim[match(runs$shard, info$shard)]
for (s in unique(runs$sim)) write.table(runs[runs$sim == s, ], file.path(outdir, paste0(s, "-runs-merged.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(decl, file.path(outdir, "declarations-merged.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(errs, file.path(outdir, "errors-merged.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# integrity
key <- paste(runs$sim, runs$cell, runs$run, runs$arm, runs$subset)
cat("duplicate (sim, cell, run, arm) keys:", sum(duplicated(key)), "\n")
exp_runs <- function(s) if (s == "s2") 21:1020 else 1:1000
for (s in unique(runs$sim)) {
  x <- runs[runs$sim == s & runs$cell %in% c("S8", "B0", "BP25", "BP50", "BU", "BC", "BM", "C3-k314", "C4-k314"), ]
  per <- tapply(x$run, x$cell, function(v) length(unique(v)))
  ok <- all(sapply(split(x, x$cell), function(z) setequal(unique(z$run), exp_runs(s))))
  cat(s, "run cells have exactly the planned run numbers:", ok, "; distinct runs per cell:", paste(names(per), per, collapse = " "), "\n")
  seeds_ok <- all(x$seed == 100000 + 10000 * c(S8 = if (s == "s2") 18 else 15, B0 = 30, BP25 = 32, BP50 = 33, BU = 34, BC = 35, BM = 36, `C3-k314` = 40, `C4-k314` = 41)[x$cell] + x$run)
  cat(s, "seeds follow 100000 + 10000 * index + run:", seeds_ok, "\n")
}
# BN BA declarations
dd <- decl[decl$cell %in% c("BN", "BA"), ]
cat("BN/BA declarations per sim and class (every seed refused as aliased expected):\n"); print(table(dd$simulator, dd$cell, dd$decl_class))
cat("distinct BN/BA runs per sim:\n"); print(tapply(dd$run, list(dd$simulator, dd$cell), function(v) length(unique(v))))
cat("one-level-batch declarations (not applicable) in any cell:", sum(decl$decl_class %in% "not_applicable" | grepl("one batch", decl$decl_class)), "\n")
cat("errors file rows by sim/arm/status:\n"); if (nrow(errs)) print(table(errs$sim, errs$cell, errs$status)) else cat("none\n")
# refusal rates merged
rr <- aggregate(cbind(runs, refused, not_applicable_one_batch_level) ~ simulator + cell + arm, rates, sum); rr$rate <- round(rr$refused / rr$runs, 4)
write.table(rr, file.path(outdir, "refusal-rates-merged.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("refusal rates > 0:\n"); print(rr[rr$refused > 0 | rr$not_applicable_one_batch_level > 0, ])
# scoring: refused rows scored as arm 1 (VAL-590 / R3-02)
runs$status <- runs$status
sc <- runs[runs$subset == "full", ]
a1 <- sc[sc$arm == 1, c("sim", "cell", "run", "fdp", "power", "n_calls")]
names(a1)[4:6] <- c("fdp1", "power1", "calls1")
sc <- merge(sc, a1, by = c("sim", "cell", "run"), all.x = TRUE)
ref <- sc$status != "ok"
sc$fdp_s <- ifelse(ref, sc$fdp1, sc$fdp); sc$power_s <- ifelse(ref, sc$power1, sc$power); sc$calls_s <- ifelse(ref, sc$calls1, sc$n_calls)
cat("rows with a non-ok status scored as arm 1:", sum(ref), "; rows with NA fdp:", sum(is.na(sc$fdp_s)), "; NA power:", sum(is.na(sc$power_s)), "\n")
agg <- aggregate(cbind(fdp_s, power_s, calls_s) ~ sim + cell + arm, sc, mean, na.rm = TRUE, na.action = na.pass)
agg$n <- as.vector(tapply(sc$run, list(sc$sim, sc$cell, sc$arm), length)[cbind(agg$sim, agg$cell, as.character(agg$arm))])
agg$refused <- as.vector(tapply(ref, list(sc$sim, sc$cell, sc$arm), sum)[cbind(agg$sim, agg$cell, as.character(agg$arm))])
write.table(agg, file.path(outdir, "scored-means.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nSCORED MEANS (fdp, power, calls; n runs; refused scored as arm 1)\n")
w <- reshape(agg[, c("sim", "cell", "arm", "fdp_s", "power_s", "n", "refused")], idvar = c("sim", "cell"), timevar = "arm", direction = "wide")
options(width = 250)
for (s in sort(unique(agg$sim))) { cat("\n==", s, "==\n"); z <- agg[agg$sim == s, ]; z$fdp_s <- round(z$fdp_s, 4); z$power_s <- round(z$power_s, 4); z$calls_s <- round(z$calls_s, 1); print(z[order(match(z$cell, c("S8", "B0", "BP25", "BP50", "BU", "BC", "BM", "C3-k314", "C4-k314")), z$arm), c("cell", "arm", "n", "refused", "fdp_s", "power_s", "calls_s")], row.names = FALSE) }
# decision table
cat("\nDECISION TABLE (point estimate; FDP margin 0.02, power margin 0.05; comparator = arm 7 primary, arm 1 beside)\n")
get <- function(s, c, a, m) { v <- agg[agg$sim == s & agg$cell == c & agg$arm == a, m]; if (length(v)) v else NA }
rows <- list()
for (s in sort(unique(agg$sim))) for (a in c(51, 52)) for (cmp in c(7, 1)) {
  cl <- c(); for (c in c("B0", "BP25", "BP50", "BU", "BC", "BM")) {
    df <- get(s, c, a, "fdp_s") - get(s, c, cmp, "fdp_s"); dp <- get(s, c, a, "power_s") - get(s, c, cmp, "power_s")
    o <- if (c == "B0") (if (dp < -0.05) "P" else "H") else if (df > 0.02) "F" else if (dp < -0.05) "P" else "H"
    cl[c] <- o
    rows[[length(rows) + 1]] <- data.frame(sim = s, arm = a, comparator = cmp, cell = c, dFDP = round(df, 4), dPower = round(dp, 4), outcome = o)
  }
  cls <- if (all(cl[c("BP25", "BP50", "BU", "BC", "BM")] == "H")) "holds" else if (any(cl[c("BP25", "BP50", "BU")] == "F")) "fragile" else "mixed"
  cat(s, "arm", a, "vs arm", cmp, ":", paste(names(cl), cl, collapse = " "), "=> class", cls, "\n")
}
write.table(do.call(rbind, rows), file.path(outdir, "decision-table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# P1 instrument check: B1 (cell S8) arm 51 vs arm 17 row by row
b1 <- sc[sc$cell == "S8" & sc$arm %in% c(17, 51), c("sim", "run", "arm", "fdp", "power", "n_calls", "bias", "rmse")]
for (s in sort(unique(b1$sim))) { z <- b1[b1$sim == s, ]; a <- z[z$arm == 17, ]; b <- z[z$arm == 51, ]; m <- merge(a, b, by = "run"); cat("P1", s, "S8 rows", nrow(m), "max |arm51 - arm17| fdp/power/calls/bias/rmse:", signif(max(abs(m$fdp.x - m$fdp.y), na.rm = TRUE), 3), signif(max(abs(m$power.x - m$power.y), na.rm = TRUE), 3), max(abs(m$n_calls.x - m$n_calls.y), na.rm = TRUE), signif(max(abs(m$bias.x - m$bias.y), na.rm = TRUE), 3), signif(max(abs(m$rmse.x - m$rmse.y), na.rm = TRUE), 3), "\n") }
