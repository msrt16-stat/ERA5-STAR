## run_buf15.R -- run any script on the buffered domain: Rscript scripts/run_buf15.R <script.R> [args...]
a <- commandArgs(trailingOnly = TRUE); DOMAIN_TAG <- "buf15"
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) a[-1] else base::commandArgs(FALSE)
source(a[1])
