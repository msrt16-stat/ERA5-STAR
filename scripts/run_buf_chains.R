## run_buf_chains.R -- (2026-12-12) start the 4 buffered-domain chains as INDEPENDENT processes.
## Run from the project folder in an R console:  source("scripts/run_buf_chains.R")
## On Windows each chain gets its own minimised console window (via 'start'), so closing R does not stop it;
## do not close those windows. Progress: logs/chain_<k>.log (written immediately). A checkpoint is saved every
## 1000 iterations: after an interruption (restart, sleep) simply source this file again -- finished chains are
## skipped and unfinished ones resume from their last checkpoint.
n_iter <- 20000; n_burn <- 10000
stopifnot(file.exists("results_my/stats_buf15_cspl8_2019-2023.rds"), file.exists("results_buf/fe_buf.rds"))
dir.create("logs", showWarnings = FALSE); win <- .Platform$OS.type == "windows"
rs <- file.path(R.home("bin"), if (win) "Rscript.exe" else "Rscript")
cat(sprintf("logical cores: %d\n", parallel::detectCores()))
for (k in 1:4) {
  if (file.exists(sprintf("results_buf/chain_%d.rds", k))) { cat(sprintf("chain %d: already done, skipped\n", k)); next }
  args <- c("scripts/star_buf_chain.R", k, n_iter, n_burn)
  if (win) shell(sprintf('start "chain %d" /MIN "%s" %s', k, rs, paste(args, collapse = " ")), wait = FALSE)
  else system2(rs, args, stdout = FALSE, stderr = sprintf("logs/chain_%d.err", k), wait = FALSE)
  cat(sprintf("chain %d started\n", k)) }
cat("Check progress with:\n  for (k in 1:4) cat(k, tail(readLines(sprintf('logs/chain_%d.log', k)), 1), '\\n')\n")
