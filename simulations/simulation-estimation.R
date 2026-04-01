##################################################################################
### batch simulation (respara) with restart + local scratch + cleanup-on-success
##################################################################################

library(doParallel)
library(foreach)
library(data.table)

## -----------------------------------------------------------------------------
## 0) User configuration
## -----------------------------------------------------------------------------

# Final (persistent) output folder
folder <- "simulations/result-each-iteration/"
dir.create(folder, recursive = TRUE, showWarnings = FALSE)

# Final store for zip (persistent)
result_store_dir <- file.path(folder, "final")
dir.create(result_store_dir, recursive = TRUE, showWarnings = FALSE)

local_root <- "C:/temp/sim_batches"
dir.create(local_root, recursive = TRUE, showWarnings = FALSE)

# Function file
fun_file <- "functions.R"

batch_size <- 5000L
n_cores <- max(1L, parallel::detectCores() - 4L)
rerun_existing_batches <- FALSE

## -----------------------------------------------------------------------------
## 1) Simulation configuration
## -----------------------------------------------------------------------------

beta <- c(`(Intercept)`=-1, x1=0.5, x2=0.5, x3=-1, x4=-0.5, x5=1, x6=-1)
methods <- c("lmer", "DP", "DP2")

base <- expand.grid(
  strata=c(20,50,100,200),
  tau2=1,
  sig2=1,
  iteration=1:10000,
  model=1:2,
  fm_val=1:2
)
B <- nrow(base)



## -----------------------------------------------------------------------------
## 2) Seeds (persistent, so restart is consistent)
## -----------------------------------------------------------------------------

seed_file <- file.path(folder, "seeds.rds")
if (file.exists(seed_file)) {
  seeds <- readRDS(seed_file)
  if (length(seeds) != B) stop("seeds.rds exists but length != nrow(base). Delete it or regenerate.")
} else {
  set.seed(20260123)  # fixed for reproducibility
  seeds <- sample.int(.Machine$integer.max, B)
  saveRDS(seeds, file = seed_file)
}

## -----------------------------------------------------------------------------
## 3) Local scratch directories (run-specific)
## -----------------------------------------------------------------------------

run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
batch_dir <- file.path(local_root, paste0("run_", run_id, "_batch-rds"))
zip_tmp_dir <- file.path(local_root, paste0("run_", run_id, "_zip"))
dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(zip_tmp_dir, recursive = TRUE, showWarnings = FALSE)

# Save meta for diagnostics / restart
saveRDS(
  list(run_id = run_id, started_at = Sys.time(), B = B, batch_size = batch_size, n_cores = n_cores),
  file = file.path(batch_dir, "run_meta.rds")
)

# Cleanup policy: delete local scratch ONLY if everything completed and zip moved successfully
cleanup_ok <- FALSE
on.exit({
  if (isTRUE(cleanup_ok)) {
    unlink(batch_dir, recursive = TRUE, force = TRUE)
    unlink(zip_tmp_dir, recursive = TRUE, force = TRUE)
    message("Local scratch cleaned up (successful completion).")
  } else {
    message("Run did not complete cleanly; local scratch kept at:\n  ", normalizePath(batch_dir, winslash = "/"))
  }
}, add = TRUE)

## -----------------------------------------------------------------------------
## 4) Restart mechanism: determine which batches are already done
## -----------------------------------------------------------------------------

n_batches <- ceiling(B / batch_size)

batch_res_path <- function(b, idx_start, idx_end)
  file.path(batch_dir, sprintf("batchres_%04d_%08d-%08d.rds", b, idx_start, idx_end))

batch_err_path <- function(b, idx_start, idx_end)
  file.path(batch_dir, sprintf("batcherr_%04d_%08d-%08d.rds", b, idx_start, idx_end))

is_batch_done <- function(res_file, err_file) {
  # "Done" means: both files exist and are readable
  if (!file.exists(res_file) || !file.exists(err_file)) return(FALSE)
  ok <- TRUE
  ok <- ok && !inherits(try(readRDS(res_file), silent = TRUE), "try-error")
  ok <- ok && !inherits(try(readRDS(err_file), silent = TRUE), "try-error")
  ok
}


## -----------------------------------------------------------------------------
## 5) Parallel backend
## -----------------------------------------------------------------------------

cl <- parallel::makeCluster(n_cores)
doParallel::registerDoParallel(cl)

# Ensure cluster shuts down even if errors happen
on.exit({
  try(parallel::stopCluster(cl), silent = TRUE)
}, add = TRUE)

# Load function file once on workers
parallel::clusterEvalQ(cl, {
  source("functions.R")
  NULL
})

# Load required packages once on workers
parallel::clusterEvalQ(cl, {
  library(data.table)
  library(lme4)
  library(clubSandwich)
  library(clue)
  library(BFI)
  library(MASS)
  NULL
})

## -----------------------------------------------------------------------------
## 6) Batch loop (skip completed batches; write atomically)
## -----------------------------------------------------------------------------

# Atomic write helper: write to temp then rename
saveRDS_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp_", sprintf("%06d", sample.int(1e6, 1)))
  saveRDS(obj, file = tmp)
  ok <- file.rename(tmp, path)
  if (!ok) stop("Failed to rename tmp to target: ", path)
  invisible(TRUE)
}

for (b in seq_len(n_batches)) {
  
  idx_start <- (b - 1L) * batch_size + 1L
  idx_end   <- min(b * batch_size, B)
  idx <- idx_start:idx_end
  
  res_file <- batch_res_path(b, idx_start, idx_end)
  err_file <- batch_err_path(b, idx_start, idx_end)
  
  # Restart: skip if already done (unless rerun requested)
  if (!rerun_existing_batches && is_batch_done(res_file, err_file)) {
    message(sprintf("Batch %d / %d already exists; skipping (i = %d..%d)", b, n_batches, idx_start, idx_end))
    next
  }
  
  message(sprintf("Batch %d / %d running (i = %d..%d)", b, n_batches, idx_start, idx_end))
  
  out_list <- foreach(i = idx,
                      .packages = c("data.table","lme4","clubSandwich","clue","BFI","MASS"),
                      .inorder = TRUE,
                      .errorhandling = "pass") %dopar% {
                        
                        set.seed(seeds[i], kind = "L'Ecuyer-CMRG")
                        
                        strata <- base$strata[i]
                        tau2   <- base$tau2[i]
                        sig2   <- base$sig2[i]
                        ite    <- base$iteration[i]
                        model  <- base$model[i]
                        fm_val <- base$fm_val[i]
                        
                        tryCatch({
                          res <- simulation_estimation(strata, beta, tau2, sig2, methods, model, fm_val)
                          
                          dt <- as.data.table(res$subres)
                          
                          dt[, `:=`(
                            success   = TRUE,
                            error     = NA_character_,
                            strata    = strata,
                            tau2      = tau2,
                            sig2      = sig2,
                            iteration = ite,
                            model     = model,
                            fm_val    = fm_val,
                            seed      = seeds[i],
                            id        = i
                          )]
                          
                          list(result_dt = dt, error_dt = NULL)
                          
                        }, error = function(e) {
                          
                          err_dt <- data.table(
                            success   = FALSE,
                            error     = conditionMessage(e),
                            strata    = strata,
                            tau2      = tau2,
                            sig2      = sig2,
                            iteration = ite,
                            model     = model,
                            fm_val    = fm_val,
                            seed      = seeds[i],
                            id        = i
                          )
                          
                          list(result_dt = NULL, error_dt = err_dt)
                        })
                      }
  
  # Aggregate on master
  res_dt_list <- lapply(out_list, `[[`, "result_dt")
  err_dt_list <- lapply(out_list, `[[`, "error_dt")
  
  res_dt <- rbindlist(res_dt_list, use.names = TRUE, fill = TRUE)
  err_dt <- rbindlist(err_dt_list, use.names = TRUE, fill = TRUE)
  
  # Save atomically (prevents partial/corrupt files in crashes)
  saveRDS_atomic(res_dt, res_file)
  saveRDS_atomic(err_dt, err_file)
}

## -----------------------------------------------------------------------------
## 7) Zip local batch artifacts and move to final
## -----------------------------------------------------------------------------

batch_files <- list.files(batch_dir, pattern = "\\.rds$", full.names = TRUE)
stopifnot(length(batch_files) > 0)

zip_name <- sprintf("all_batches_%s.zip", run_id)

old_wd <- getwd()
setwd(batch_dir)

# Create zip in batch_dir (basename only)
utils::zip(zipfile = zip_name, files = basename(batch_files))

setwd(old_wd)

zip_src  <- file.path(batch_dir, zip_name)
zip_dest <- file.path(result_store_dir, zip_name)

ok_move <- file.rename(zip_src, zip_dest)
if (!ok_move || !file.exists(zip_dest)) {
  stop("Zip was created but could not be moved to final folder: ", zip_dest)
}

message("Zip saved to: ", normalizePath(zip_dest, winslash = "/"))

# Mark success -> triggers cleanup in on.exit()
cleanup_ok <- TRUE






















