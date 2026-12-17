# KIT-444 live probe (runner only): does UniProt answer the strain-level entry under taxonomy_id:4932 and not organism_id:4932?
ask <- function(q) {
  resp <- httr2::request("https://rest.uniprot.org/uniprotkb/search") |>
    httr2::req_url_query(query = q, format = "tsv", fields = "accession,organism_id,organism_name") |>
    httr2::req_user_agent("MultiScholaR") |> httr2::req_timeout(30) |>
    httr2::req_retry(max_tries = 3L) |> httr2::req_error(is_error = function(r) FALSE) |> httr2::req_perform()
  cat("QUERY:", q, "\nSTATUS:", httr2::resp_status(resp), " RELEASE:", httr2::resp_header(resp, "x-uniprot-release"), "\n")
  cat(httr2::resp_body_string(resp), "\n\n")
}
ask("accession:P02309 AND taxonomy_id:4932")
ask("accession:P02309 AND organism_id:4932")
ask("accession:P02309 AND organism_id:559292")
