say <- function(...) cat(format(Sys.time(), "%H:%M:%OS3"), ..., "\n")
imports <- c("configr","DT","dplyr","forcats","fs","future","ggplot2","ggplotify","ggrepel","gh","golem","gridExtra","gtools",
  "here","htmlwidgets","httr","igraph","ini","janitor","jsonlite","knitr","limma","logger","logging","magick","magrittr",
  "multidplyr","openxlsx","optparse","pacman","patchwork","plotly","png","purrr","qvalue","R6","rappdirs","RColorBrewer","readr",
  "readxl","rlang","rmarkdown","rstudioapi","ruv","shiny","shinydashboard","shinyFiles","shinyjqui","shinyjs","stringr","tibble",
  "tictoc","tidyr","viridis","vroom","writexl")
load_imports <- function() for (n in imports) suppressWarnings(suppressMessages(requireNamespace(n, quietly = TRUE)))
# one worker as the application starts it: file output, marked tree, polled for its end, then dropped
unit <- function(code = "Sys.sleep(0.3)") {
  marker <- withr::with_preserve_seed(ps::ps_mark_tree())
  on.exit(Sys.unsetenv(marker))
  p <- processx::process$new(file.path(R.home("bin"), "Rscript.exe"), c("--vanilla", "-e", code), stdout = tempfile(),
    stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE, windows_hide_window = TRUE, env = c("current", X = "1"))
  list(p = p, marker = marker)
}
finish <- function(u) { while (u$p$is_alive()) Sys.sleep(0.05); try(ps::ps_kill_tree(u$marker), silent = TRUE); u$p$get_exit_status() }
