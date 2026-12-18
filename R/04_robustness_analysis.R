# ============================================================
# 04_robustness_analysis.R
# Compare propensity-score estimators for overall and cancer-specific survival.
#   - 1:1 nearest (reference)
#   - 1:2 nearest (more controls per case)
#   - FULL matching (uses all patients, weighted)
#   - IPTW (ATE, trimmed) for comparison
# Reference = RT; effect = treatmentRP (RP vs RT).
# ============================================================

suppressWarnings(suppressMessages({
  library(tidyverse); library(MatchIt); library(survival); library(broom)
}))

setfac <- function(d) {
  d %>% mutate(
    treatment = factor(treatment, levels = c("RT","RP")),
    age_group = factor(age_group, levels = c("<65","65-74",">=75")),
    race = factor(race, levels = c("White","Black","Other/Unknown")),
    marital = factor(marital, levels = c("Married","Unmarried","Unknown")),
    year = factor(year),
    t_group = factor(t_group, levels = c("T1","T2","T3","T3b","T4")),
    psa_group = factor(psa_group, levels = c("<=20","20-100",">100","Unknown")),
    gleason_group = factor(gleason_group, levels = c("<=7","8","9-10","Unknown")),
    chemo = factor(chemo, levels = c("No/Unknown","Yes"))
  )
}

dir.create("03_tables", showWarnings = FALSE, recursive = TRUE)
dat <- setfac(readRDS(file.path("02_derived_data", "analysis_dat_N1M0.rds")))
ps_f <- treatment ~ age_group + race + marital + year + psa_group + gleason_group + t_group + chemo
need <- c("treatment","age_group","race","marital","year","psa_group","gleason_group",
          "t_group","chemo","survival_months_num","os_event","css_event","fg_status")
dat <- dat[complete.cases(dat[, need]), ]

hr <- function(m, label, outcome) {
  r <- tidy(m, exponentiate = TRUE, conf.int = TRUE) %>% filter(term == "treatmentRP")
  data.frame(method = label, outcome = outcome,
             HR = r$estimate, low = r$conf.low, high = r$conf.high, p = r$p.value)
}

run_one <- function(method, ratio = 1) {
  set.seed(20240617)
  args <- list(formula = ps_f, data = dat, method = method, distance = "glm")
  if (method == "nearest") { args$caliper <- 0.2; args$ratio <- ratio; args$replace <- FALSE }
  m <- do.call(matchit, args)
  md <- match.data(m)
  lbl <- if (method == "full") "Full matching" else paste0("Nearest 1:", ratio)
  os  <- coxph(Surv(survival_months_num, os_event)  ~ treatment, data = md, weights = weights, robust = TRUE)
  css <- coxph(Surv(survival_months_num, css_event) ~ treatment, data = md, weights = weights, robust = TRUE)
  cat("\n--", lbl, "-- matched n =", nrow(md),
      "| OS ev =", sum(md$os_event), "| CSS ev =", sum(md$css_event), "\n")
  bind_rows(hr(os, lbl, "OS"), hr(css, lbl, "CSS"))
}

safe <- function(expr) tryCatch(expr, error = function(e) { cat("skip:", conditionMessage(e), "\n"); NULL })
res <- bind_rows(
  safe(run_one("nearest", 1)),
  safe(run_one("nearest", 2)),
  safe(run_one("full"))
)

# IPTW for reference
psm <- glm(ps_f, data = dat, family = binomial)
ps <- predict(psm, type = "response")
dat$w <- ifelse(dat$treatment == "RP", 1/ps, 1/(1-ps))
dat$w <- pmin(dat$w, quantile(dat$w, 0.99))
os_i  <- coxph(Surv(survival_months_num, os_event)  ~ treatment, data = dat, weights = w, robust = TRUE)
css_i <- coxph(Surv(survival_months_num, css_event) ~ treatment, data = dat, weights = w, robust = TRUE)
res <- bind_rows(res, hr(os_i, "IPTW (ATE, trim)", "OS"), hr(css_i, "IPTW (ATE, trim)", "CSS"))

res <- res %>% arrange(outcome, method)
write_csv(res, file.path("03_tables", "N1_Table_Robustness_PS_methods.csv"))
cat("\n========== ROBUSTNESS: RP vs RT across PS methods ==========\n")
print(as.data.frame(res), digits = 3)
