# KIT-351 (K351-07): one live UniProt smoke check of the design-step lookup, run on a runner (never on the laptop).
# It picks 100 public accessions of mixed length and organism (human, yeast, E. coli; reviewed and unreviewed), sends
# them in ONE request of 100 terms through `directUniprotDownload`, once without and once with the organism term, and
# checks: every requested accession is returned, no next page is announced, nothing is flagged incomplete.
# The result is written to kit351-smoke-out/smoke-summary.tsv; the script stops with an error when a check fails.
suppressMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
out_dir <- "kit351-smoke-out"
dir.create(out_dir, showWarnings = FALSE)

pick <- function(query, n) {
  response <- httr2::request("https://rest.uniprot.org/uniprotkb/search") |>
    httr2::req_url_query(query = query, size = n, format = "tsv", fields = "accession") |>
    httr2::req_user_agent("MultiScholaR-smoke") |>
    httr2::req_retry(max_tries = 3L) |>
    httr2::req_perform()
  utils::read.delim(text = httr2::resp_body_string(response), stringsAsFactors = FALSE)$Entry
}
human_reviewed <- pick("reviewed:true AND organism_id:9606", 40L)
human_other <- pick("reviewed:false AND organism_id:9606", 20L)
yeast <- pick("reviewed:true AND organism_id:559292", 20L)
ecoli <- pick("reviewed:true AND organism_id:83333", 20L)
accessions <- unique(c(human_reviewed, human_other, yeast, ecoli))[1:100]
stopifnot(length(accessions) == 100L, anyNA(accessions) == FALSE)
human <- unique(c(human_reviewed, human_other))
cat(sprintf("accessions: %d (lengths %s)\n", length(accessions), paste(names(table(nchar(accessions))), collapse = "/")))

run <- function(organism_filter) {
  conditions <- character()
  messages <- character()
  value <- withCallingHandlers(
    ns$directUniprotDownload(
      input_tbl = data.frame(Protein.Ids = accessions, stringsAsFactors = FALSE),
      output_path = file.path(out_dir, sprintf("raw-filter-%s.tsv", organism_filter)),
      taxon_id = 9606, batch_size = 100L, timeout = 120, api_delay = 0.1, organism_filter = organism_filter
    ),
    warning = function(w) {
      conditions <<- c(conditions, paste(class(w)[1L], conditionMessage(w)))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, conditions = conditions, chunks = grep("^Split into", messages, value = TRUE))
}

without_term <- run(FALSE)
with_term <- run(TRUE)
summary <- data.frame(
  case = c("no organism term", "organism term 9606"),
  requested = 100L,
  rows = c(nrow(without_term$value), nrow(with_term$value)),
  requested_returned = c(sum(accessions %in% without_term$value$Entry), sum(accessions %in% with_term$value$Entry)),
  unrequested_returned = c(sum(!without_term$value$Entry %in% accessions), sum(!with_term$value$Entry %in% accessions)),
  chunks = c(without_term$chunks, with_term$chunks),
  conditions = c(paste(without_term$conditions, collapse = "; "), paste(with_term$conditions, collapse = "; ")),
  stringsAsFactors = FALSE
)
utils::write.table(summary, file.path(out_dir, "smoke-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)

stopifnot(
  "no organism term: all 100 returned" = summary$requested_returned[1L] == 100L,
  "no organism term: no unrequested entry" = summary$unrequested_returned[1L] == 0L,
  "no organism term: one request" = grepl("into 1 chunks", summary$chunks[1L], fixed = TRUE),
  "no organism term: nothing flagged" = !nzchar(summary$conditions[1L]),
  "organism term: the human accessions are returned" = all(intersect(accessions, human) %in% with_term$value$Entry),
  "organism term: no unrequested entry" = summary$unrequested_returned[2L] == 0L,
  "organism term: nothing flagged" = !nzchar(summary$conditions[2L])
)
cat("KIT-351 smoke: PASS\n")
