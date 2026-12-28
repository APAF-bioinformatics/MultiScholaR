# Binary packages of the snapshot the application is built from; none of the application itself.
options(timeout = 900)
cran <- "https://packagemanager.posit.co/cran/2026-07-30"
bioc <- paste0("https://bioconductor.org/packages/3.23/", c("bioc", "data/annotation"))
options(repos = c(CRAN = cran, BIOC = bioc[[1]], ANN = bioc[[2]]))
want <- c("arrow","duckdb","qs2","stringfish","RcppParallel","nanoarrow","processx","ps","later","httpuv","promises","shiny",
  "Cairo","ragg","png","ComplexHeatmap","circlize","websocket","filelock","configr","DT","dplyr","forcats","fs","future","ggplot2",
  "ggplotify","ggrepel","gh","golem","gridExtra","gtools","here","htmlwidgets","httr","igraph","ini","janitor","jsonlite","knitr",
  "limma","logger","logging","magick","magrittr","multidplyr","openxlsx","optparse","pacman","patchwork","plotly","purrr","qvalue",
  "R6","rappdirs","RColorBrewer","readr","readxl","rlang","rmarkdown","rstudioapi","ruv","shinydashboard","shinyFiles","shinyjqui",
  "shinyjs","stringr","tibble","tictoc","tidyr","viridis","vroom","writexl","withr")
have <- rownames(available.packages(type = "binary"))
cat("not available:", setdiff(want, have), "\n")
install.packages(intersect(want, have), type = "binary", Ncpus = 4L)
p <- installed.packages()[, c("Package", "Version")]
for (n in intersect(want, rownames(p))) cat("PKG", n, p[n, "Version"], "\n")
