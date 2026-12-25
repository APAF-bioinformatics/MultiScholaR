a <- commandArgs(TRUE); src <- a[[1]]; out <- a[[2]]
load1 <- function(t) { x <- utils::read.delim(gzfile(file.path(src, sprintf("up_%s.tsv.gz", t))), quote = "", colClasses = "character", check.names = FALSE)
  names(x) <- c("Entry", "Name", "Protein", "Gene", "Seq", "GO"); x$Gene <- sub(";.*", "", x$Gene); x[nzchar(x$Gene) & nchar(x$Seq) < 1500, ] }
build <- function(name, taxon, os, up_re, down_re, groups, n, seed, go) {
  set.seed(seed); x <- load1(taxon); x <- x[!duplicated(x$Gene), ]
  pick <- function(d, k) d[sort(sample.int(nrow(d), min(k, nrow(d)))), ]
  is_up <- grepl(up_re, x$Gene); is_down <- grepl(down_re, x$Gene) & !is_up
  up <- pick(x[is_up, ], 40); down <- pick(x[is_down, ], 40)
  bg <- pick(x[!is_up & !is_down & grepl("GO:", x$GO), ], n - nrow(up) - nrow(down))
  o <- sample.int(nrow(bg)); small <- bg[o[1:20], ]; dup <- bg[o[21:45], ]; ddn <- bg[o[46:70], ]
  all <- rbind(up, down, bg); eff <- matrix(0, nrow(all), length(groups), dimnames = list(all$Entry, groups))
  eff[up$Entry, go] <- runif(nrow(up), 1.2, 2.2); eff[down$Entry, go] <- -runif(nrow(down), 1.2, 2.2)
  eff[small$Entry, go] <- runif(20, 0.55, 0.75); if (go == "KO") eff[dup$Entry, "DRUG"] <- runif(25, 1.2, 2.2) else eff[ddn$Entry, "DRUG"] <- -runif(25, 1.2, 2.2)
  reps <- 4L; v <- eff[, rep(seq_along(groups), each = reps)] + rnorm(nrow(all), 24, 2) + matrix(rnorm(nrow(all) * reps * length(groups), 0, 0.12), nrow(all))
  samples <- paste0(rep(groups, each = reps), "_", seq_len(reps)); colnames(v) <- samples
  for (g in groups[-1]) { A <- v[, paste0(g, "_", 1:4)]; B <- v[, paste0("WT_", 1:4)]; d <- rowMeans(A) - rowMeans(B)
    s <- sqrt((apply(A, 1, var) + apply(B, 1, var)) / 4); q <- p.adjust(2 * pt(-abs(d / s), 6), "BH")
    cat(name, g, "sig", sum(q < .05), "up", sum(q < .05 & d > 0), "down", sum(q < .05 & d < 0), "0<d<1", sum(q < .05 & d > 0 & d < 1), "min q", signif(min(q), 2), "\n") }
  nm <- sub(" [(\\[].*", "", all$Protein); i <- sample.int(nrow(all))
  tab <- data.frame(Protein.IDs = all$Entry, Majority.protein.IDs = all$Entry, Protein.names = nm, Gene.names = all$Gene, stats::setNames(as.data.frame(round(2^v, 1)), paste0("LFQ.intensity.", samples)), Potential.contaminant = "", Reverse = "")[i, ]
  w <- function(d, f) utils::write.table(d, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
  w(tab, paste0(name, "_proteinGroups.txt")); w(data.frame(sample = samples, group = rep(groups, each = reps)), paste0(name, "_design.tsv"))
  writeLines(sprintf(">sp|%s|%s %s OS=%s OX=%s GN=%s PE=1 SV=1\n%s", all$Entry, all$Name, nm, os, taxon, all$Gene, all$Seq), file.path(out, paste0(name, ".fasta")))
  w(rbind(data.frame(accession = up$Entry, gene = up$Gene, set = "go_up"), data.frame(accession = down$Entry, gene = down$Gene, set = "go_down"), data.frame(accession = small$Entry, gene = small$Gene, set = "go_small_up"),
    data.frame(accession = dup$Entry, gene = dup$Gene, set = "drug_up"), data.frame(accession = ddn$Entry, gene = ddn$Gene, set = "drug_down")), paste0(name, "_truth.tsv"))
}
build("human", 9606, "Homo sapiens", "^(NDUF[ABSCV][0-9]+|COX[4-8][A-C]?[0-9]?|UQCR[A-Z0-9]+|ATP5(F1|M|P)[A-Z0-9]+|SDH[A-D])$", "^RP[LS][0-9]+[AXLY]?[0-9]?$", c("WT", "KO", "DRUG", "SHAM"), 900, 20261224, "KO")
build("yeast", 559292, "Saccharomyces cerevisiae (strain ATCC 204508 / S288c)", "^(COX[0-9]+[AB]?|QCR[0-9]+|ATP[0-9]+|CYT1|NDI1|SDH[0-9]|COR1|RIP1)$", "^RP[LS][0-9]+[AB]?$", c("WT", "HEAT", "DRUG"), 900, 20261225, "HEAT")
