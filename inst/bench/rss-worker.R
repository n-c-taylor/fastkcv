# One configuration for the peak-memory measurements, run in a fresh R
# process under /usr/bin/time -v by bench-rss.R (bench::mark() only sees R
# allocations, not the C++ ones).
#
#   Rscript inst/bench/rss-worker.R <config> <n>
#
# Configs (all start by loading the packages and the cached data set):
#   base            nothing more (baseline for the data-based configs)
#   kcv             fastkcv() leave-one-out
#   prepare         kcv_prepare() only
#   engine_base     also builds the covariance matrix C (baseline for engine)
#   engine          C, then kcv_cov() leave-one-out
#   engine_r        the pure-R pipeline (variogramLine covariance and
#                   kcv_engine_r), leave-one-out
#   krige.cv5       gstat::krige.cv(nfold = 5)
# Prints one line "RESULT key=value ..." with the elapsed time of the
# measured step.

source(file.path("inst", "bench", "common.R"))

args <- commandArgs(trailingOnly = TRUE)
config <- args[1]
n <- as.integer(args[2])

out <- list(config = config, n = n)
d <- sim_data(n)
model <- sim_model()
out$time <- switch(config,
  base = 0,
  kcv = system.time(fastkcv(z ~ 1, ~ x + y, d, model = model))[["elapsed"]],
  prepare = system.time(kcv_prepare(z ~ 1, ~ x + y, d,
    model = model))[["elapsed"]],
  engine_base = ,
  engine = {
    C <- fastkcv:::covariance_matrix(model, as.matrix(d[, c("x", "y")]))
    if (config == "engine") {
      system.time(kcv_cov(C, matrix(1, n, 1), d$z,
        seq_len(n)))[["elapsed"]]
    } else {
      0
    }
  },
  engine_r = system.time(kcv_r(z ~ 1, ~ x + y, d, model,
    seq_len(n)))[["elapsed"]],
  krige.cv5 = system.time(krige.cv(z ~ 1, ~ x + y, d, model = model,
    nfold = withr::with_seed(5, fold_random(~ x + y, d, k = 5)),
    verbose = FALSE))[["elapsed"]],
  stop("unknown config ", config)
)
cat("RESULT", paste0(names(out), "=", unlist(out)), "\n")
