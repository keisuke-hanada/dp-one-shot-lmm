library(lme4)
library(dplyr)
library(tidyr)
library(ggplot2)

### functions ###
source("functions.R")



### data loading ###
dpath <- file.path("real-data-analysis", "CHOP-Covid-19.rds")
if (!file.exists(dpath)) {
  id_data <- "1eSLj-vAwAOqlM1PV8WSdYl-fNcouWdme"
  pooled_actual_data <- read.csv(sprintf("https://docs.google.com/uc?id=%s&export=download", id_data))
  saveRDS(pooled_actual_data, file=dpath)
}

dat01 <- readRDS(dpath) %>% mutate(
  gender = ifelse(gender=="male", 1, 0)
)



### baseline analysis ###
fm <- log_ct_result ~ gender + std_age + gender * std_age + drive_thru_ind_factor + (1|clinic_name)

p <- 5
sy <- sd(dat01$log_ct_result)
my <- mean(dat01$log_ct_result)
dat02 <- dat01 %>% mutate(
  log_ct_result = (log_ct_result - my) / sy
)


lmm_actual <- lmer(fm, data = dat02)
summary(lmm_actual)
s <- summary(lmm_actual)
s$coefficients[,1] * sy



### DP-ML ###
cnames <- unique(dat01$clinic_name)
fm_fix <- log_ct_result ~ gender + std_age + gender * std_age + drive_thru_ind_factor
# fm_fix <- log_ct_result ~ gender + std_age + drive_thru_ind_factor

N <- nrow(dat01)
ssdp_fit <- function(delta=1/N, epsilon=Inf) {
  ssdp_val <- lapply(cnames, function(cname) {
    dsub <- subset(dat02, subset=clinic_name==cname)
    return( ssdp(fm_fix, dsub, delta=delta, epsilon=epsilon) )
  })
  
  fit <- lm_ssdp(formula = fm_fix, ssdata = ssdp_val, method = "ML")
  fit
  vcov_fit <- try(vcov(fit, type = "sandwich"))
  if (class(vcov_fit)[1] == "try-error") {
    p <- length(coef(fit))-2
    vcov_fit <- matrix(NA, p,p)
  }
  se_fit <- sqrt(diag(vcov_fit))
  
  
  cl_fit <- coef(fit)[1:ncol(vcov_fit)] - qnorm(1 - 0.05/2) * se_fit
  cu_fit <- coef(fit)[1:ncol(vcov_fit)] + qnorm(1 - 0.05/2) * se_fit
  
  res <- cbind(coef=coef(fit)[-(length(cl_fit)+1:2)], se=se_fit, cl_fit, cu_fit)
  return( list(fit=fit, res=res) )
}

fit0 <- ssdp_fit(delta=0.5, epsilon=Inf)



library(foreach)
library(doParallel)
library(doRNG)

rda_func <- function(iteration, delta, epsilon, seed = 20251217) {
  
  registerDoRNG(seed)
  
  na_res <- fit0$res
  na_res[,] <- NA_real_
  
  fit1 <- foreach(
    ite = 1:iteration,
    .combine = "c",
    .init = list(),
    .multicombine = TRUE,
    .packages = c("lme4", "dplyr", "tidyr", "ggplot2"),
    .export   = c("ssdp_fit", "fit0", "dat02", "cnames", "fm_fix")
  ) %dopar% {
    
    source("functions.R")
    
    out <- tryCatch(
      {
        tmp <- ssdp_fit(delta = delta, epsilon = epsilon)
        list(ok = TRUE, res = tmp$res)
      },
      error = function(e) {
        list(ok = FALSE, res = na_res, msg = conditionMessage(e))
      }
    )
    
    list(out)
  }
  
  ok_vec <- vapply(fit1, `[[`, logical(1), "ok")
  n_ok <- sum(ok_vec)
  n_ng <- length(ok_vec) - n_ok
  message(sprintf("epsilon=%s: ok=%d, error=%d", epsilon, n_ok, n_ng))
  
  coefs_fit1 <- sapply(fit1, function(x) x$res[, 1])
  l2coef <- sqrt(apply((coefs_fit1 - fit0$res[, 1])^2, 2, mean))
  se_fit1 <- sapply(fit1, function(x) x$res[, 2])
  total_se_ratio <- sqrt(colSums(se_fit1^2, na.rm=TRUE) / sum(fit0$res[, 2]^2))
  
  data.frame(
    iteration = iteration,
    delta = delta,
    epsilon = epsilon,
    coef = l2coef,
    se = total_se_ratio,
    ok = n_ok,
    error = n_ng
  )
}


ncore <- max(1, parallel::detectCores() - 4)
cl <- makeCluster(ncore)
registerDoParallel(cl)

eps <- c(1, 2, 4, 6, 8, 10, 12, 16, 20)
result <- lapply(eps, function(e) rda_func(iteration=10000, delta=1/N, epsilon=e) )

stopCluster(cl)
registerDoSEQ()

results <- do.call(rbind, result)


saveRDS(results, file="real-data-analysis/rda-results.rds")

results <- readRDS(file="real-data-analysis/rda-results.rds")

result_long <- results %>% gather(
  key=var, value=val, -iteration, -delta, -epsilon, -error, -ok
) %>% mutate(
  epsilon = factor(epsilon, eps)
)


g1 <- result_long %>% subset(epsilon %in% c(4,8,12,16)) %>%
  ggplot(aes(x = epsilon, y = val)) +
  geom_violin() +
  labs(
    x = expression(epsilon[0]),
    y = "Estimated value"
  ) +
  facet_wrap(~ var, scales = "free_y",
             labeller = as_labeller(c(
               coef = "L2 privacy cost",
               se = "SE inflation factor"
             ))
  ) +
  theme(
    strip.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11)
  )
g1

ggsave("real-data-analysis/rda-results.pdf", g1, device="pdf", dpi=300, width=8, height=4)



### all numerical results ###
qs <- c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
mk_sum <- function(dat){
  out <- by(dat$val, dat$epsilon, function(x){
    round(as.numeric(quantile(x, qs, na.rm = TRUE)), 3)
  })
  out <- do.call(rbind, out)
  out <- data.frame(
    epsilon = eps,
    out,
    check.names = FALSE
  )
  colnames(out) <- c("epsilon", paste0("q", qs))
  rownames(out) <- NULL
  out
}

sumres1 <- mk_sum(subset(result_long, var == "coef"))
sumres2 <- mk_sum(subset(result_long, var == "se"))


library(knitr)
library(kableExtra)
kable(
  sumres1,
  format    = "latex",
  booktabs  = TRUE,
  longtable = FALSE,
  align     = "c"
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 9)


kable(
  sumres2,
  format    = "latex",
  booktabs  = TRUE,
  longtable = FALSE,
  align     = "c"
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 9)






