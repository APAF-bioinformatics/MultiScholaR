# Calls isatty(<which>) and writes the number of calls done to TTY_LOG. TTY_MODE: calls | cli | processx
log <- Sys.getenv("TTY_LOG"); which <- as.integer(Sys.getenv("TTY_FD")); most <- as.numeric(Sys.getenv("TTY_CALLS"))
say <- function(...) cat(..., "\n", file = log, append = TRUE)
say("start", as.character(getRversion()), "pid", Sys.getpid())
mode <- Sys.getenv("TTY_MODE", "calls")
if (mode == "cli") { say("loading cli"); loadNamespace("cli"); say("cli loaded"); cli::num_ansi_colors(); say("DONE 1"); quit(status = 0) }
if (mode == "processx") { # the parent has no pipe of its own; its child has standard input as a processx pipe
  p <- processx::process$new(Sys.getenv("RSCRIPT"), c("--vanilla", Sys.getenv("TTY_SCRIPT")), env = c("current", TTY_MODE = "calls", TTY_FD = "0"),
    stdin = "|", stdout = paste0(log, ".child"), stderr = "2>&1")
  p$wait(600000); say("child exit", p$get_exit_status()); quit(status = if (identical(p$get_exit_status(), 0L)) 0 else 99) }
con <- getConnection(which); seen <- isatty(con); say("first call returned", seen, "calls 1")
# Heap in motion as while packages load: blocks of many sizes are kept, so the heap keeps growing, then released.
i <- 1; set.seed(NULL)
while (i < most) {
  keep <- vector("list", 20000L); size <- sample(130:3000, 20000L, TRUE)
  for (k in seq_along(keep)) { keep[[k]] <- raw(size[k]); isatty(con); isatty(con) }
  i <- i + 40000; say("calls", format(i, scientific = FALSE))
}
say("DONE", format(i, scientific = FALSE))
