# Audit probe (not for merge): other data (the same samples and design, other intensities) imported after a load.
zz11Import <- function(lane_id) {
  lane <- read_e2e_manifest()[[lane_id]]
  seed <- e2e_lane_seed_path(lane); other <- paste0("zz_other_", lane$seed_file)
  x <- utils::read.delim(seed, check.names = FALSE, quote = "", colClasses = "character")
  columns <- if (identical(lane_id, "prot_dia")) c("Precursor.Quantity", "Precursor.Normalised") else grep("^LFQ.intensity", names(x), value = TRUE)
  protein <- x[[if (identical(lane_id, "prot_dia")) "Protein.Group" else "Protein.IDs"]]; run <- if (identical(lane_id, "prot_dia")) x$Run
  withr::with_seed(11, {
    level <- stats::setNames(exp(stats::rnorm(length(unique(protein)), 0, .8)), unique(protein))
    for (column in columns) {
      factor <- if (is.null(run)) (if (grepl("KO", column)) level[protein] else 1) else ifelse(grepl("KO", run), level[protein], 1)
      value <- suppressWarnings(as.numeric(x[[column]])); x[[column]] <- ifelse(is.na(value), x[[column]], format(round(value * factor * exp(stats::rnorm(length(value), 0, .1)), 1), scientific = FALSE, trim = TRUE))
    }
  })
  file <- file.path(dirname(seed), other); utils::write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE); on.exit(unlink(file), add = TRUE)
  cat("\n## other data:", other, "bytes", file.size(file), "of", file.size(seed), "\n")
  # The first and the third window read the other data, the second (whose session is loaded) the lane's own.
  original <- zz6; env <- new.env(parent = environment(zz6Import))
  assign("zz6", function(id) { a <- original(id); start <- a$start; own <- a$lane$seed_file
    a$start <- function(root, label, ...) { a$lane$seed_file <- if (identical(label, "ZZQ")) own else other; cat("   data of this window:", a$lane$seed_file, "\n"); start(root, label, ...) }; a }, env)
  run <- zz6Import; environment(run) <- env; run(lane_id)
}
