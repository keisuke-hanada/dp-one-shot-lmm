## =========================================================
## Simulation summary with Relative MSE vs lmer (capped at >10)
##  - Split violin plots for DP vs DP2 (same ep position)
##  - y-range/scale aligned to p_split_with_lmer: log10, ylim [0.01, 100]
## =========================================================

library(data.table)
library(ggplot2)
library(introdataviz)
library(scales)
library(dplyr)
library(tidyr)
library(gt)
library(knitr)
library(kableExtra)
library(grid)

folder <- file.path("simulations", "result-each-iteration", "final")

zip_files <- list.files(folder, pattern = "\\.zip$", ignore.case = TRUE, full.names = TRUE)
zip_file <- zip_files[length(zip_files)]

tmp_dir <- tempfile("unzipped_")
dir.create(tmp_dir)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
unzip(zip_file, exdir = tmp_dir)

files <- list.files(tmp_dir, pattern = "^batchres.*\\.rds$", ignore.case = TRUE,
                    full.names = TRUE, recursive = TRUE)
message("Number of RDS files: ", length(files))

lst <- lapply(files, readRDS)
results <- rbindlist(lst, use.names = TRUE, fill = TRUE)
results <- results %>%
  subset(success == TRUE) %>%
  mutate(
    bias     = val - true,
    mse      = bias^2,
    cp       = cil <= true & true <= ciu,
    cilength = ciu - cil,
    fm       = fm_val
  )

## ---- method -> Method / ep ----
results[, c("Method", "ep") := {
  x <- method
  Method <- sub("-.*$", "", x)
  ep_str <- fifelse(grepl("-", x, fixed = TRUE), sub("^.*-", "", x), NA_character_)
  ep <- as.numeric(sub("^-", "", ep_str))
  list(Method, ep)
}]

dt <- as.data.table(results)

z975 <- qnorm(0.975)
dt[, se := (ciu - cil) / (2 * z975)]

## =========================================================
## (A) Error from true parameter (already fixed): p_split_with_lmer
## =========================================================
err_truth <- dt[
  , .(L2_err_truth = sqrt(sum((val - true)^2))),
  by = .(method, model, fm, strata, tau2, sig2, iteration, Method, ep)
]

# keep_ep   <- c(NA, 0.5, 1, 2, 4)
# factor_ep <- c("Ref", "0.5", "1", "2", "4")
keep_ep   <- c(NA, 1, 2, 4, 6, 8, 10, 12, 16, 20)
factor_ep <- c("Ref", "1", "2", "4", "6", "8", "10", "12", "16", "20")

dt2 <- as.data.table(err_truth)
dt2 <- dt2[
  (Method %in% c("lmer", "DP", "DP2")) &
    (Method == "lmer" | ep %in% keep_ep)
]

dt2[, ep_x := fifelse(Method == "lmer", "Ref", as.character(ep))]
dt2[, ep_f := factor(ep_x, levels = factor_ep)]

p_split_with_lmer <- ggplot() +
  introdataviz::geom_split_violin(
    data = dt2[Method %in% c("DP", "DP2")],
    aes(x = ep_f, y = L2_err_truth, fill = Method),
    trim = TRUE, alpha = 0.6
  ) +
  geom_violin(
    data = dt2[Method == "lmer"],
    aes(x = ep_f, y = L2_err_truth, fill = Method),
    trim = TRUE, alpha = 0.25, width = 0.9, fill = "blue"
  ) +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10, 100),
    labels = c("0.01", "0.1", "1", "10", "100")
  ) +
  coord_cartesian(ylim = c(0.01, 100)) +
  labs(
    y = expression(L[2]~"error from true parameter"),
    x = expression(epsilon),
    fill = NULL
  ) +
  facet_grid(strata ~ fm + model)

# print
p_split_with_lmer


## =========================================================
## (B) Privacy cost vs lmer: split violin, same y-scale/range as p_split_with_lmer
## =========================================================
base_est <- dt[method == "lmer",
               .(coef, iteration, model, fm, strata, base_val = val)]

dt_small <- dt[, .(method, coef, iteration, model, fm, strata, true, val, cil, ciu, se, sig2, tau2)]
dtm <- merge(
  dt_small,
  base_est,
  by = c("coef", "iteration", "model", "fm", "strata"),
  all.x = TRUE
)

err_priv <- dtm[
  method != "lmer",
  .(L2_priv_cost = sqrt(sum((val - base_val)^2))),
  by = .(method, model, fm, strata, tau2, sig2, iteration)
]

## method -> Method / ep (for err_priv)
err_priv <- as.data.table(err_priv)
err_priv[, c("Method", "ep") := {
  x <- method
  Method <- sub("-.*$", "", x)
  ep_str <- fifelse(grepl("-", x, fixed = TRUE), sub("^.*-", "", x), NA_character_)
  ep <- as.numeric(sub("^-", "", ep_str))
  list(Method, ep)
}]

keep_ep_priv   <- keep_ep[!is.na(keep_ep)]
factor_ep_priv <- factor_ep[factor_ep != "Ref"] # "0.5","1","2","4"

dt_priv <- err_priv[
  (Method %in% c("DP", "DP2")) & (ep %in% keep_ep_priv)
]

dt_priv[, ep_f := factor(as.character(ep), levels = factor_ep_priv)]

p_split_priv <- ggplot() +
  introdataviz::geom_split_violin(
    data = dt_priv,
    aes(x = ep_f, y = L2_priv_cost, fill = Method),
    trim = TRUE, alpha = 0.6
  ) +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10, 100),
    labels = c("0.01", "0.1", "1", "10", "100")
  ) +
  coord_cartesian(ylim = c(0.000001, 100)) +
  labs(
    y = expression(L[2]~"privacy cost"),
    x = expression(epsilon),
    fill = NULL
  ) +
  facet_grid(strata ~ fm + model)

# print
p_split_priv


## =========================================================
## (C) SE inflation vs lmer: split violin, same y-scale/range as p_split_with_lmer
## =========================================================
base_se <- dt[method == "lmer",
              .(coef, iteration, model, fm, strata, base_se = se)]

dt3 <- merge(
  dt_small,
  base_se,
  by = c("coef", "iteration", "model", "fm", "strata"),
  all.x = TRUE
)

se_infl <- dt3[
  method != "lmer",
  .(SE_inflation = sqrt(sum(se^2)) / sqrt(sum(base_se^2))),
  by = .(method, model, fm, strata, tau2, sig2, iteration)
]

## method -> Method / ep (for se_infl)
se_infl <- as.data.table(se_infl)
se_infl[, c("Method", "ep") := {
  x <- method
  Method <- sub("-.*$", "", x)
  ep_str <- fifelse(grepl("-", x, fixed = TRUE), sub("^.*-", "", x), NA_character_)
  ep <- as.numeric(sub("^-", "", ep_str))
  list(Method, ep)
}]


dt_se2 <- se_infl[
  (Method %in% c("DP", "DP2") & ep<=20)
]
sum_med <- dt_se2[
  , .(
    med = median(SE_inflation, na.rm = TRUE),
    q25 = quantile(SE_inflation, 0.25, na.rm = TRUE),
    q75 = quantile(SE_inflation, 0.75, na.rm = TRUE)
  ),
  by = .(Method, ep, strata, fm, model)
]

p_med <- ggplot(
  sum_med,
  aes(x = ep, y = med, color = Method, group = Method)
) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.0) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.3,
    alpha = 0.6
  ) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_log10(breaks=c(1,10)) +
  coord_cartesian(ylim = c(0.95, 10)) +
  labs(
    x = expression(epsilon[0]),
    y = "SE inflation factor (median & IQR)",
    color = NULL
  ) +
  facet_grid(strata ~ fm + model)

p_med


dt_se2[, ep_f := factor(as.character(ep), levels = factor_ep_priv)]
p_split_med <- ggplot() +
  geom
  introdataviz::geom_split_b(
    data = dt_se2,
    aes(x = ep_f, y = SE_inflation, fill = Method),
    trim = TRUE, alpha = 0.6
  ) +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10, 100),
    labels = c("0.01", "0.1", "1", "10", "100")
  ) +
  coord_cartesian(ylim = c(0.95, 10)) +
  labs(
    y = expression(L[2]~"privacy cost"),
    x = expression(epsilon),
    fill = NULL
  ) +
  facet_grid(strata ~ fm + model)

# print
p_split_med




## =========================================================
## (D) Patchwork pages (g1/g2/g3) + (E) Multi-page PDF output
##  - Apply B's y-range rule to privacy cost:
##      fm==1:  ylim [0.01, 100]
##      fm==2:  ylim [1e-7, 100]
##  - Apply C's median line (median + IQR) to SE inflation in g3
## =========================================================
library(patchwork)

## ---- helper: y-range for privacy cost by fm ----
priv_ylim <- function(fm_val) {
  if (isTRUE(fm_val == 1)) c(0.01, 100) else c(1e-7, 100)
}

## ---- helper: common log10 scale for L2-type panels ----
scale_log01_100 <- function() {
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10, 100),
    labels = c("0.01", "0.1", "1", "10", "100")
  )
}

## ---- helper: SE-inflation median+IQR summary for a slice ----
summarise_seinfl_med <- function(se_infl_dt, keep_eps = keep_ep_priv) {
  # keep_eps: numeric vector, e.g., c(0.5,1,2,4)
  d <- as.data.table(se_infl_dt)[
    (Method %in% c("DP","DP2")) & (ep %in% keep_eps)
  ]
  d[
    , .(
      med = median(SE_inflation, na.rm = TRUE),
      q25 = quantile(SE_inflation, 0.25, na.rm = TRUE),
      q75 = quantile(SE_inflation, 0.75, na.rm = TRUE)
    ),
    by = .(Method, ep, strata, fm, model)
  ][
    , ep_f := factor(as.character(ep), levels = factor_ep_priv)
  ][]
}


## =========================================================
## (D) Single page (example) using the new rules
## =========================================================

theme_common <- theme(
  axis.text.x  = element_text(angle = 0, hjust = 0.5),
  axis.title.y = element_text(size = 15),
  axis.text    = element_text(size = 12),
  plot.margin  = margin(5.5, 5.5, 5.5, 5.5)
)

x_labs_ref <- c(
  Ref   = "Ref",
  `1`   = expression(epsilon[0] == 1),
  `2`   = expression(epsilon[0] == 2),
  `4`   = expression(epsilon[0] == 4),
  `6`   = expression(epsilon[0] == 6),
  `8`   = expression(epsilon[0] == 8),
  `10`   = expression(epsilon[0] == 10),
  `12`   = expression(epsilon[0] == 12),
  `16`   = expression(epsilon[0] == 16),
  `20`   = expression(epsilon[0] == 20)
)
x_labs_dp <- x_labs_ref[names(x_labs_ref) != "Ref"]

# Example setting
fval  <- 1
mval  <- 2
stval <- 100

d1 <- dt2[fm == fval & model == mval & strata == stval]
d2 <- dt_priv[fm == fval & model == mval & strata == stval]
d3_sum <- summarise_seinfl_med(se_infl)[fm == fval & model == mval & strata == stval]

# ---- g1: error from truth (same as A) ----
g1 <- ggplot() +
  introdataviz::geom_split_violin(
    data = d1[Method %in% c("DP","DP2")],
    aes(x = ep_f, y = L2_err_truth, fill = Method),
    trim = TRUE, alpha = 0.6
  ) +
  geom_violin(
    data = d1[Method == "lmer"],
    aes(x = ep_f, y = L2_err_truth),
    trim = TRUE, alpha = 0.25, width = 0.9, fill = "blue"
  ) +
  scale_log01_100() +
  coord_cartesian(ylim = c(0.01, 100)) +
  labs(y = expression(L[2]~"error from"~beta[0]), x = NULL, fill = NULL) +
  theme_common +
  scale_x_discrete(labels = x_labs_ref)

# ---- g2: privacy cost (apply fm-specific ylim rule) ----
g2 <- ggplot() +
  introdataviz::geom_split_violin(
    data = d2,
    aes(x = ep_f, y = L2_priv_cost, fill = Method),
    trim = TRUE, alpha = 0.6
  ) +
  scale_log01_100() +
  coord_cartesian(ylim = priv_ylim(fval)) +
  labs(y = expression(L[2]~"privacy cost"), x = NULL, fill = NULL) +
  theme_common +
  scale_x_discrete(labels = x_labs_dp)

# ---- g3: SE inflation (median + IQR line; reflect C) ----
g3 <- ggplot(d3_sum, aes(x = ep_f, y = med, color = Method, group = Method)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.0) +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.25, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_log10(
    breaks = c(1, 1.2, 1.5, 2, 3, 5, 10),
    labels = c("1.0","1.2","1.5","2","3","5","10")
  ) +
  coord_cartesian(ylim = c(0.95, 10)) +
  labs(y = "SE inflation factor (median & IQR)", x = NULL, color = NULL) +
  theme_common +
  scale_x_discrete(labels = x_labs_dp)

ctitle <- paste(
  ifelse(mval == 1, "Random intercept", "Random intercept + slope"),
  ifelse(fval == 1, "Model specified", "Model misspecified"),
  paste0("K = ", stval),
  sep = " / "
)

g_all <- g1 + g2 + g3 +
  plot_layout(ncol = 3, widths = c(1, 1, 1)) +
  plot_annotation(
    title = ctitle,
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 20))
  )

g_all


## =========================================================
## (E) Multi-page PDF output with the same rules
## =========================================================

make_page <- function(fval, mval, stval, eps) {
  d1 <- dt2[fm == fval & model == mval & strata == stval] %>% subset(ep %in% c(NA,eps))
  d2 <- dt_priv[fm == fval & model == mval & strata == stval] %>% subset(ep %in% eps)
  d3_sum <- summarise_seinfl_med(se_infl)[fm == fval & model == mval & strata == stval] %>% subset(ep %in% eps)
  
  
  legend_inset <- theme(
    legend.position      = c(0.98, 0.98),   # inside: top-right
    legend.justification = c(1, 1),
    legend.direction     = "vertical",
    legend.title         = element_blank(),
    legend.background    = element_rect(fill = alpha("white", 0.75), color = NA),
    legend.key           = element_rect(fill = NA, color = NA),
    legend.box.background = element_blank(),
    legend.text          = element_text(size = 9),
    legend.margin        = margin(2, 2, 2, 2)
  )
  
  
  g1 <- ggplot() +
    introdataviz::geom_split_violin(
      data = d1[Method %in% c("DP","DP2")],
      aes(x = ep_f, y = L2_err_truth, fill = Method),
      trim = TRUE, alpha = 0.6
    ) +
    geom_violin(
      data = d1[Method == "lmer"],
      aes(x = ep_f, y = L2_err_truth),
      trim = TRUE, alpha = 0.25, width = 0.9, fill = "blue"
    ) +
    scale_log01_100() +
    coord_cartesian(ylim = c(0.01, 100)) +
    labs(y = expression(L[2]~"error from"~beta[0]), x = NULL, fill = NULL) +
    theme_common +
    legend_inset +
    scale_x_discrete(labels = x_labs_ref)
  
  g2 <- ggplot() +
    introdataviz::geom_split_violin(
      data = d2,
      aes(x = ep_f, y = L2_priv_cost, fill = Method),
      trim = TRUE, alpha = 0.6
    ) +
    scale_log01_100() +
    coord_cartesian(ylim = priv_ylim(fval)) +
    labs(y = expression(L[2]~"privacy cost"), x = NULL, fill = NULL) +
    theme_common +
    theme(legend.position = "none") +
    scale_x_discrete(labels = x_labs_dp)
  
  pd <- position_dodge(width = 0.3)

  y_top <- 10
  d3_plot <- copy(d3_sum)[
    , `:=`(
      med_cap   = pmin(med, y_top),
      q25_cap   = pmin(q25, y_top),
      q75_cap   = pmin(q75, y_top),
      over_med  = med > y_top,
      show_iqr  = med <= y_top
    )
  ]
  g3 <- ggplot(d3_plot, aes(x = ep_f, y = med_cap, color = Method, group = Method)) +
    geom_line(linewidth = 0.6, position = pd) +
    geom_point(
      data = d3_plot[over_med == FALSE],
      size = 2.0,
      position = pd
    ) +
    geom_point(
      data = d3_plot[over_med == TRUE],
      aes(y = y_top),
      shape = 24,
      fill = "white",
      stroke = 0.9,
      size = 2.8,
      position = pd, show.legend=FALSE
    ) +
    geom_errorbar(
      data = d3_plot[show_iqr == TRUE],
      aes(ymin = q25, ymax = q75),
      width = 0.25,
      alpha = 0.6,
      position = pd
    ) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    coord_cartesian(ylim = c(1, y_top)) +
    labs(y = "SE inflation factor (median & IQR)", x = NULL, color = NULL) +
    scale_y_continuous(breaks = c(1,4,7,10)) +
    theme_common +
    legend_inset +
    scale_x_discrete(labels = x_labs_dp)

  ctitle <- paste(
    ifelse(mval == 1, "Random intercept", "Random intercept + slope"),
    ifelse(fval == 1, "Model specified", "Model misspecified"),
    paste0("K = ", stval),
    sep = " / "
  )
  
  g1 + g2 + g3 +
    plot_layout(ncol = 3, widths = c(1, 1, 1)) +
    plot_annotation(
      title = ctitle,
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 20))
    )
}

fm_list     <- c(1, 2)
model_list  <- c(1, 2)
strata_list <- c(20, 50, 100, 200)

out_pdf <- "simulations/result-each-iteration/result-plot-all.pdf"
pdf(out_pdf, width = 14, height = 4, onefile = TRUE)

for (fm in fm_list) {
  for (model in model_list) {
    for (strata in strata_list) {
      print(make_page(fm, model, strata, eps=c(2,4,8,12,16)))
    }
  }
}

dev.off()






## SE calibration check (table + plot)
##  - results is a data.table (or can be converted)
##  - requires: dplyr, tidyr, ggplot2, knitr, kableExtra
## =========================================================

results <- as.data.table(results)

## ---- parse method -> Method / ep (epsilon) ----
results[, c("Method", "ep") := {
  x <- method
  Method <- sub("-.*$", "", x)  # lmer / DP / DP2 / ...
  ep_str <- fifelse(grepl("-", x, fixed = TRUE), sub("^.*-", "", x), NA_character_)
  ep <- suppressWarnings(as.numeric(ep_str))
  list(Method, ep)
}]

## ---- SE from CI width (Wald-type) ----
results[, se_hat := (ciu - cil) / (2 * z975)]

## ---- Monte Carlo SD vs mean(SE_hat) ----
se_check <- results[
  ,
  .(
    mc_sd   = sd(val),
    mean_se = mean(se_hat),
    ratio   = mean(se_hat) / sd(val),
    ratio_CR1  = mean(se_hat) / sd(val) * strata / (strata-1),
    ratio_CR1p = mean(se_hat) / sd(val) * strata / (strata-6),
    ratio_CR1S = mean(se_hat) / sd(val) * (strata*(mean(N)-1)) / ((strata-1)*(mean(N)-6))
  ),
  by = .(Method, ep, method, coef, strata, tau2, sig2, model, fm)
]

se_check


## ---- Plot: ratio (Intercept), DP vs DP2 colored, epsilon on x ----
se_check %>%
  subset(Method %in% c("lmer", "DP","DP2") & coef == "(Intercept)") %>%
  ggplot(aes(x = ep, y = ratio, color = Method, group = Method)) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  scale_x_continuous(breaks = sort(unique(se_check$ep[is.finite(se_check$ep)]))) +
  facet_grid(strata ~ fm + model, scales = "free_y") +
  labs(x = expression(epsilon), y = "mean(SE_hat) / MC SD", color = NULL)

## =========================================================
## Tables (wide): DP and DP2 side-by-side for each epsilon
## =========================================================


se_check

sc <- as.data.table(se_check)

sc[, Model := factor(ifelse(model == 1, "Random intercept", "Random intercept + slope"), levels=c("Random intercept", "Random intercept + slope"))]
sc[, FM    := factor(ifelse(fm    == 1, "Model specified", "Model misspecified"), levels=c("Model specified", "Model misspecified"))]
sc[, eps := fifelse(is.infinite(ep), "Inf", as.character(ep))]
eps_levels <- c("1", "2", "4", "6", "8", "10", "12", "16", "20", "Inf")
coef_target <- "x1"
grid_eps <- sc[
  coef == coef_target & Method %in% c("DP", "DP2"),
  .(Model, FM, Strata = strata, epsilon = eps)
] %>%
  distinct() %>%
  mutate(epsilon = factor(epsilon, levels = eps_levels)) %>%
  arrange(FM, Model, Strata, epsilon)

grid_eps_dt <- as.data.table(grid_eps)

lmer_dt <- sc[
  coef == coef_target & Method == "lmer",
  .(Model, FM, Strata = strata, R = ratio, R1=ratio_CR1, R1p=ratio_CR1p, R1S=ratio_CR1S)
]

tab_long <- merge(
  grid_eps_dt,
  lmer_dt,
  by = c("Model", "FM", "Strata"),
  all.x = TRUE
)

dp_wide <- sc[
  coef == coef_target & Method %in% c("DP", "DP2"),
  .(Model, FM, Strata = strata, epsilon = eps, Method, ratio)
] %>%
  mutate(epsilon = factor(epsilon, levels = eps_levels)) %>%
  tidyr::pivot_wider(names_from = Method, values_from = ratio)

dp_wide_CR1 <- sc[
  coef == coef_target & Method %in% c("DP", "DP2"),
  .(Model, FM, Strata = strata, epsilon = eps, Method, ratio_CR1)
] %>%
  mutate(epsilon = factor(epsilon, levels = eps_levels)) %>%
  tidyr::pivot_wider(names_from = Method, values_from = ratio_CR1, names_prefix = "CR1")

dp_wide_CR1p <- sc[
  coef == coef_target & Method %in% c("DP", "DP2"),
  .(Model, FM, Strata = strata, epsilon = eps, Method, ratio_CR1p)
] %>%
  mutate(epsilon = factor(epsilon, levels = eps_levels)) %>%
  tidyr::pivot_wider(names_from = Method, values_from = ratio_CR1p, names_prefix = "CR1p")

dp_wide_CR1S <- sc[
  coef == coef_target & Method %in% c("DP", "DP2"),
  .(Model, FM, Strata = strata, epsilon = eps, Method, ratio_CR1S)
] %>%
  mutate(epsilon = factor(epsilon, levels = eps_levels)) %>%
  tidyr::pivot_wider(names_from = Method, values_from = ratio_CR1S, names_prefix = "CR1S")



dp_wide_dt <- as.data.table(dp_wide)
dp_wide_CR1_dt <- as.data.table(dp_wide_CR1)
dp_wide_CR1p_dt <- as.data.table(dp_wide_CR1p)
dp_wide_CR1S_dt <- as.data.table(dp_wide_CR1S)

tab_ratio <- merge(
  tab_long,
  dp_wide_dt,
  by = c("Model", "FM", "Strata", "epsilon"),
  all.x = TRUE
) %>% merge(
  dp_wide_CR1, by = c("Model", "FM", "Strata", "epsilon"), all.x = TRUE
) %>% merge(
  dp_wide_CR1p, by = c("Model", "FM", "Strata", "epsilon"), all.x = TRUE
) %>% merge(
  dp_wide_CR1S, by = c("Model", "FM", "Strata", "epsilon"), all.x = TRUE
)

tab_ratio <- tab_ratio %>%
  arrange(FM, Model, Strata, epsilon) %>%
  mutate(
    FM = ifelse(FM=="Model specified", "Spec", "Misspec"),
    Model = ifelse(Model=="Random intercept", "Int", "Int + slope"),
    R = ifelse(is.na(R), "", sprintf("%.2f", R)),
    DP   = ifelse(is.na(DP),   "", sprintf("%.2f", DP)),
    DP2  = ifelse(is.na(DP2),  "", sprintf("%.2f", DP2)),
    R1 = ifelse(is.na(R1), "", sprintf("%.2f", R1)),
    CR1DP   = ifelse(is.na(CR1DP),   "", sprintf("%.2f", CR1DP)),
    CR1DP2  = ifelse(is.na(CR1DP2),  "", sprintf("%.2f", CR1DP2)),
    R1p = ifelse(is.na(R1p), "", sprintf("%.2f", R1p)),
    CR1pDP   = ifelse(is.na(CR1pDP),   "", sprintf("%.2f", CR1pDP)),
    CR1pDP2  = ifelse(is.na(CR1pDP2),  "", sprintf("%.2f", CR1pDP2)),
    R1S = ifelse(is.na(R1S), "", sprintf("%.2f", R1S)),
    CR1SDP   = ifelse(is.na(CR1SDP),   "", sprintf("%.2f", CR1SDP)),
    CR1SDP2  = ifelse(is.na(CR1SDP2),  "", sprintf("%.2f", CR1SDP2))
  ) %>%
  select(
    Model, FM, Strata, epsilon,
    R, DP, DP2,
    R1, CR1DP, CR1DP2,
    R1p, CR1pDP, CR1pDP2,
    R1S, CR1SDP, CR1SDP2
  )
tab_ratio

kable(
  tab_ratio,
  format    = "latex",
  booktabs  = TRUE,
  longtable = TRUE,
  align     = "lllcccc",
  caption   = paste0("SE calibration ratio for $", coef_target, "$.")
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 9)



tab_ratio_sub <- tab_ratio %>% subset(epsilon %in% c(2, 4, 8, 12, 16) & Model=="Int" & FM=="Spec")
tab_ratio_sub

kable(
  tab_ratio_sub %>% select(-Model, -FM, -R1, -CR1DP, -CR1DP2, -R1S, -CR1SDP, -CR1SDP2),
  format    = "latex",
  booktabs  = TRUE,
  longtable = FALSE,
  align     = "lccccccccccccc",
  caption   = paste0("SE calibration ratio for $", coef_target, "$.")
) %>%
  kable_styling(latex_options = c("repeat_header"), font_size = 9)


