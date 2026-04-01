library(lme4)
library(clubSandwich)
library(BFI)
library(MASS)
library(foreach)
library(doParallel)
library(zip)


### functions ###
source("functions.R")


##################################################################################
### iteration ###
##################################################################################

## simulation configuration ##

### local
folder_local <- "simulations/local/"
dir.create(folder_local, recursive = TRUE, showWarnings = FALSE)

### zip
folder_dest <- file.path("simulations", "result-reconstruction")
dir.create(folder_dest, recursive = TRUE, showWarnings = FALSE)


base <- expand.grid(
  n=2:20, 
  p=c(3,5,10),
  iteration=1:10000
)
nrow(base)


## seeds ##
B <- nrow(base)
seeds <- sample.int(.Machine$integer.max, B)


### batching ###
batch_size <- 5000L
batches <- split(seq_len(B), ceiling(seq_len(B) / batch_size))


ncores <- detectCores() - 4
cl <- makeCluster(ncores)
registerDoParallel(cl)
clusterEvalQ(cl, {
  source("functions.R")
  NULL
})


### iteration ###
for (b in seq_along(batches)) {
  idx <- batches[[b]]
  
  f_rds  <- file.path(folder_local, sprintf("batch_%04d.rds", b))
  f_done <- file.path(folder_local, sprintf("batch_%04d.done", b))

  res_batch <- foreach(i = idx,
                       .packages = c("lme4","clubSandwich","clue","BFI","MASS")) %dopar% {
                         
                         set.seed(seeds[i], kind = "L'Ecuyer-CMRG")
                         
                         n   <- base$n[i]
                         ite <- base$iteration[i]
                         p   <- base$p[i]
                         
                         main <- tryCatch({
                           res <- simulation_reconstruction(n = n, p = p)
                           list(success = TRUE, result = res)
                         }, error = function(e) {
                           list(success = FALSE, error = conditionMessage(e))
                         })
                         
                         c(main, list(n = n, p = p, iteration = ite, seed = seeds[i], id = i))
                       }
  
  tmp <- paste0(f_rds, ".tmp")
  saveRDS(res_batch, file = tmp)
  file.rename(tmp, f_rds)
  
  file.create(f_done)
  
  message(sprintf("Saved batch %d/%d", b, length(batches)))
}


parallel::stopCluster(cl)



## ----------------------------
## zip and send (after completion)
## ----------------------------
done_files <- list.files(folder_local, pattern = "\\.done$", full.names = TRUE)
if (length(done_files) != length(batches)) {
  warning("Not all batches are completed. Zip step is skipped.")
} else {
  zipfile_local <- file.path(folder_local, "results_batches.zip")
  rds_files <- list.files(folder_local, pattern = "^batch_[0-9]+\\.rds$", full.names = TRUE)
  
  if (file.exists(zipfile_local)) file.remove(zipfile_local)
  zip::zipr(zipfile = zipfile_local, files = rds_files)
  
  zipfile_dest <- file.path(folder_dest, paste0("results_batches_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"))
  file.copy(zipfile_local, zipfile_dest, overwrite = TRUE)
  
  message("Zip created and copied to destination: ", zipfile_dest)
}



##################################################################################
### summarize ###
##################################################################################

zip_path <- zipfile_dest

tmp_root <- file.path(tempdir(), paste0("tmp_unzip_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(tmp_root, recursive = TRUE, showWarnings = FALSE)

zinfo <- utils::unzip(zip_path, list = TRUE)
head(zinfo$Name)

batch_names <- zinfo$Name[grepl("^batch_[0-9]+\\.rds$", zinfo$Name)]
utils::unzip(zip_path, files = batch_names, exdir = tmp_root)
batch_files <- list.files(
  tmp_root,
  pattern = "^batch_[0-9]+\\.rds$",
  full.names = TRUE
)

df <- do.call(rbind, lapply(batch_files, function(f) {
  
  batch <- readRDS(f)
  
  do.call(rbind, lapply(batch, function(x) {
    
    if (!isTRUE(x$success)) return(NULL)
    
    cbind(
      n   = x$n,
      p   = x$p,
      ite = x$iteration,
      x$result
    )
  }))
}))


unlink(tmp_root, recursive = TRUE, force = TRUE)


df$epsilon <- ifelse(is.na(df$epsilon), 0, df$epsilon)

ad <- aggregate(cbind(reconst, reconst2) ~ n+p+Method+epsilon, data=df, mean)
ad

ad$Method <- ifelse(ad$epsilon!=0, paste(ad$Method, "(", ad$epsilon, ")", sep=""), ad$Method)

library(ggplot2)
library(ggbreak)
library(dplyr)
library(tidyr)

ad_long <- ad %>%
  pivot_longer(
    cols = c(reconst, reconst2),
    names_to = "type",
    values_to = "value"
  )
ad_long$type <- factor(
  ad_long$type,
  levels = c("reconst", "reconst2"),
  labels = c("Matrix-level rate", 
             "Element-level rate")
)
ad_long$p_lab <- factor(
  ad_long$p,
  labels = paste0("p = ", sort(unique(ad_long$p)))
)
desired_order <- c("Ref", "DP(20)", "DP(16)", "DP(12)", "DP(10)", "DP(8)", "DP(6)", "DP(4)", "DP(2)", "DP(1)")
ad_long$Method <- gsub("^dp", "DP", ad_long$Method, ignore.case = TRUE)
ad_long$Method <- gsub("Non-dp", "Ref", ad_long$Method, ignore.case = TRUE)
ad_long <- ad_long %>% subset(subset=Method %in% desired_order)
ad_long$Method <- factor(
  ad_long$Method,
  levels = desired_order
)

sad_long <- subset(ad_long, subset=(Method %in% c("Ref", "DP(16)", "DP(12)", "DP(8)", "DP(4)", "DP(2)")))

shape_values <- c(16, 17, 15, 3, 4, 8, 7, 9)

g <- ggplot(data=sad_long, aes(x=n, y=value, group=Method, linetype=Method, color=Method)) +
  geom_hline(yintercept=c(0,0.2,1), linetype=2, linewidth=0.5) +
  geom_line(linewidth = 0.8) +
  geom_point(size=1.5) +
  labs(
    x = "Sample size (n)",
    y = "Reconstruction rate"
  ) +
  facet_grid(type~p_lab) +
  theme(
    legend.position="right",
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.text = element_text(size = 12),
    strip.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 12),
    legend.key.size = unit(1.2, "lines")
  )
g

ggsave(paste(folder_dest, "/result-dp-check.pdf", sep=""), g, device="pdf", dpi=300, width=10, height=6)

aggres <- list(ad=ad_long, g=g)
saveRDS(aggres, file=paste(folder_dest, "/results.rds", sep=""))

