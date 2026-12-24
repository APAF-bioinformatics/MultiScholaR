# Vendor-style tables with made-up numbers. Headings: xcms featureDefinitions()/featureValues(); Progenesis QI and Compound Discoverer as in public
# exports; MS-DIAL 5 as written by its AlignmentCSVExporter (four rows above the names).
vendor_files <- function(d) {
  sam <- c("KO_1","KO_2","KO_3","WT_1","WT_2","WT_3"); n <- 30; set.seed(3)
  q <- function() round(2^matrix(rnorm(n*6, 18, 1), n), 1)
  wt <- function(x, f, sep = ",", col = TRUE) { utils::write.table(x, file.path(d, f), sep = sep, row.names = FALSE, col.names = col, quote = FALSE, na = ""); f }
  addq <- function(x, nm) { m <- q(); for (i in 1:6) x[[nm[i]]] <- m[, i]; x }
# XCMS: cbind(featureDefinitions(x), featureValues(x))
x <- data.frame(feature_id = sprintf("FT%03d", 1:n), mzmed = runif(n,100,900), mzmin = runif(n,100,900), mzmax = runif(n,100,900), rtmed = runif(n,30,900), rtmin = runif(n,30,900), rtmax = runif(n,30,900), npeaks = 6L, KO = 3L, WT = 3L, ms_level = 1L)
wt(addq(x, paste0(sam, ".mzML")), "xcms_features.csv")
# Progenesis QI: two rows above the names; normalised block and raw block with the same run names
p <- data.frame("Compound" = sprintf("%.2f_%.4fm/z", runif(n,1,10), runif(n,100,900)), "Neutral mass (Da)" = NA_real_, "m/z" = runif(n,100,900), "Charge" = 1L, "Retention time (min)" = runif(n,1,10), "Chromatographic peak width (min)" = runif(n,.02,.1), "Identifications" = 0L, "Anova (p)" = runif(n), "Max Fold Change" = runif(n,1,4), "Highest Mean" = "KO", "Lowest Mean" = "WT", "Isotope Distribution" = "100 - 36.9", "Maximum Abundance" = runif(n,1e4,1e6), "Minimum CV%" = runif(n,5,60), check.names = FALSE)
m1 <- q(); m2 <- q(); tail <- data.frame("Accepted Compound ID" = NA, "Accepted Description" = NA, "Adducts" = "M+H", "Formula" = NA, "Score" = NA, "Fragmentation Score" = NA, "Mass Error (ppm)" = NA, "Isotope Similarity" = NA, "Retention Time Error (mins)" = NA, "Compound Link" = NA, check.names = FALSE)
hdr <- c(names(p), sam, sam, names(tail)); body <- cbind(p, m1, m2, tail)
lines <- c(paste(c(rep("", 14), "Normalised abundance", rep("", 5), "Raw abundance", rep("", 15)), collapse = ","), paste(c(rep("", 14), "KO","","","WT","","","KO","","","WT", rep("", 12)), collapse = ","), paste(hdr, collapse = ","), apply(body, 1, \(r) paste(ifelse(is.na(r), "", trimws(r)), collapse = ",")))
writeLines(lines, file.path(d, "progenesis_as_written.csv")); writeLines(lines[-(1:2)], file.path(d, "progenesis_rows_deleted.csv"))
# Compound Discoverer
cd <- data.frame("Checked" = "FALSE", "Tags" = NA, "Name" = c(paste("Compound", 1:20), rep(NA, 10)), "Formula" = "C6 H12 O6", "Annot. Source: Predicted Compositions" = "Full match", "Annot. DeltaMass [ppm]" = runif(n,-3,3), "Calc. MW" = runif(n,100,900), "m/z" = runif(n,100,900), "RT [min]" = runif(n,1,20), "Area (Max.)" = runif(n,1e5,1e7), "# ChemSpider Results" = 1:n, "mzCloud Best Match" = runif(n,50,99), "Reference Ion" = "[M+H]+1", check.names = FALSE)
g <- q(); cd[["Group Area: KO"]] <- g[,1]; cd[["Group Area: WT"]] <- g[,2]; cd[["Group CV [%]: KO"]] <- runif(n,5,40); cd[["Group CV [%]: WT"]] <- runif(n,5,40); cd[["Ratio: (KO) / (WT)"]] <- runif(n,.3,3); cd[["P-value: (KO) / (WT)"]] <- runif(n)
wt(addq(cd, sprintf("Area: %s.raw (F%d)", sam, 1:6)), "compound_discoverer.csv")
wt(addq(cd, sprintf("Area: %s.raw (F%d)", sam, 1:6)), "compound_discoverer.txt", sep = "\t")
# MS-DIAL 5 alignment: Class, File type, Injection order, Batch ID, then the names
mh <- c("Alignment ID","Average Rt(min)","Average Mz","Metabolite name","Adduct type","Post curation result","Fill %","MS/MS assigned","Reference RT","Reference m/z","Formula","Ontology","INCHIKEY","SMILES","Annotation tag (VS1.0)","RT matched","m/z matched","MS/MS matched","Comment","Manually modified for quantification","Manually modified for annotation","Isotope tracking parent ID","Isotope tracking weight number","RT similarity","m/z similarity","Simple dot product","Weighted dot product","Reverse dot product","Matched peaks count","Matched peaks percentage","Total score","S/N average","Spectrum reference file name","MS1 isotopic spectrum","MS/MS spectrum")
md <- as.data.frame(matrix("null", n, length(mh))); names(md) <- mh; md[["Alignment ID"]] <- 0:(n-1); md[["Average Rt(min)"]] <- round(runif(n,1,10),3); md[["Average Mz"]] <- round(runif(n,100,900),5); md[["Metabolite name"]] <- paste("PC", 1:n); md[["Fill %"]] <- 1; md[["Isotope tracking parent ID"]] <- 0:(n-1); md[["Isotope tracking weight number"]] <- 0
md <- addq(md, sam); md2 <- cbind(md, KO = q()[,1], WT = q()[,1], KO = q()[,1]/10, WT = q()[,1]/10)
top <- function(lab, v, tail) paste(c(rep("", length(mh)-1), lab, v, tail), collapse = "\t")
rows <- apply(md2, 1, \(r) paste(trimws(r), collapse = "\t"))
L <- c(top("Class", rep(c("KO","WT"), each=3), rep("NA",4)), top("File type", rep("Sample",6), rep("NA",4)), top("Injection order", 1:6, rep("NA",4)), top("Batch ID", rep(1,6), c("Average","Average","Stdev","Stdev")), paste(c(mh, sam, "KO","WT","KO","WT"), collapse = "\t"), rows)
writeLines(L, file.path(d, "msdial_alignment_as_written.txt")); writeLines(L[-(1:4)], file.path(d, "msdial_alignment_rows_deleted.txt"))

  f <- c(xcms = "xcms_features.csv", progenesis_as_written = "progenesis_as_written.csv", progenesis_rows_deleted = "progenesis_rows_deleted.csv", compound_discoverer = "compound_discoverer.csv",
    msdial_as_written = "msdial_alignment_as_written.txt", msdial_rows_deleted = "msdial_alignment_rows_deleted.txt")
  stats::setNames(as.list(file.path(d, f)), names(f))
}
