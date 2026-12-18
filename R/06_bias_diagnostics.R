# ============================================================
# 06_bias_diagnostics.R
# Negative-control outcomes, calibration, E-values, landmark analyses,
# reverse Kaplan-Meier follow-up, staging-source assessment, and treatment-group profiles.
# ============================================================

suppressWarnings(suppressMessages({
  library(tidyverse)
  library(survival)
  library(MatchIt)
  library(boot)
}))

set.seed(20261010)
TAB <- "03_tables/"
DER <- "02_derived_data/"
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
dir.create(DER, showWarnings = FALSE, recursive = TRUE)
N_BOOT <- 400

dat  <- readRDS(paste0(DER, "analysis_dat_N1M0.rds"))
full <- readRDS(paste0(DER, "analysis_dat_N1M0_full.rds"))

# ---- Shared settings ----------------------------------------------------

prep <- function(df) {
  df %>% mutate(
    rp        = as.integer(treatment == "RP"),
    age_group = factor(age_group,     levels = c("<65", "65-74", ">=75")),
    race      = factor(race,          levels = c("White", "Black", "Other/Unknown")),
    marital   = factor(marital,       levels = c("Married", "Unmarried", "Unknown")),
    yearf     = factor(year),
    psa_group = factor(psa_group,     levels = c("<=20", "20-100", ">100", "Unknown")),
    gleason_group = factor(gleason_group, levels = c("<=7", "8", "9-10", "Unknown")),
    t_group   = factor(t_group,       levels = c("T1", "T2", "T3", "T3b", "T4")),
    chemo     = factor(chemo,         levels = c("No/Unknown", "Yes")),
    # Negative-control outcome: death from causes other than prostate cancer
    oc_event  = as.integer(other_raw ==
                             "Dead (attributable to causes other than this cancer dx)")
  )
}
dat <- prep(dat)

covars   <- c("age_group", "race", "marital", "yearf",
              "psa_group", "gleason_group", "t_group", "chemo")
rhs      <- paste(covars, collapse = " + ")
ps_form  <- as.formula(paste("rp ~", rhs))
cox_adj  <- function(ev) as.formula(paste0("Surv(survival_months_num, ", ev, ") ~ rp + ", rhs))
cox_trt  <- function(ev) as.formula(paste0("Surv(survival_months_num, ", ev, ") ~ rp"))

hr_row <- function(fit, estimator, outcome, events) {
  s  <- summary(fit)
  i  <- which(rownames(s$coefficients) == "rp")
  tibble(estimator = estimator, outcome = outcome,
         HR    = unname(s$conf.int[i, "exp(coef)"]),
         lower = unname(s$conf.int[i, "lower .95"]),
         upper = unname(s$conf.int[i, "upper .95"]),
         p     = unname(s$coefficients[i, ncol(s$coefficients)]),
         events = events)
}

outcomes <- tribble(
  ~ev,         ~label,
  "os_event",  "Overall survival",
  "css_event", "Cancer-specific survival",
  "oc_event",  "Other-cause death (negative control)"
)

# ============================================================
# A. Negative-control outcomes
#
# Other-cause mortality is used as a negative-control outcome to assess
# the potential influence of residual confounding.
# ============================================================

cat("\n========== A. Negative-control outcomes ==========\n")

# A1. Multivariable Cox models in the full cohort
adj_tab <- pmap_dfr(outcomes, function(ev, label)
  hr_row(coxph(cox_adj(ev), data = dat), "Multivariable adjustment",
         label, sum(dat[[ev]])))

# A2. IPTW (ATE, truncated at the 99th percentile)
ps <- glm(ps_form, data = dat, family = binomial())$fitted.values
w  <- ifelse(dat$rp == 1, 1 / ps, 1 / (1 - ps))
dat$iptw <- pmin(w, quantile(w, 0.99))

iptw_pt <- pmap_dfr(outcomes, function(ev, label)
  hr_row(coxph(cox_trt(ev), data = dat, weights = iptw, robust = TRUE),
         "IPTW (ATE, trimmed)", label, sum(dat[[ev]])))

# A3. 1:1 propensity-score matching
# The primary matching specification uses 1:1 nearest-neighbour matching,
# a 0.2 standardised caliper on the logit propensity score, and m.order = "data".
mo <- matchit(ps_form, data = dat, method = "nearest", distance = "glm",
              link = "logit", caliper = 0.2, std.caliper = TRUE,
              m.order = "data", replace = FALSE)
mdat <- match.data(mo)
cat(sprintf("Matched pairs: %d\n", nrow(mdat) / 2))
saveRDS(mdat, paste0(DER, "analysis_dat_N1M0_after_PSM_final.rds"))
write_csv(mdat, paste0(DER, "analysis_dat_N1M0_after_PSM_final.csv"))

psm_tab <- pmap_dfr(outcomes, function(ev, label)
  hr_row(coxph(cox_trt(ev), data = mdat), "1:1 PS matching",
         label, sum(mdat[[ev]])))

# A4. Fine-Gray competing-risk analysis for prostate-cancer death
fg <- coxph(Surv(fgstart, fgstop, fgstatus) ~ rp + .,
            data = finegray(Surv(survival_months_num, factor(fg_status,
                              levels = c(0, 1, 2),
                              labels = c("censor", "cancer", "other"))) ~ .,
                            data = dat %>%
                              select(survival_months_num, fg_status, rp, all_of(covars)),
                            etype = "cancer"),
            weights = fgwt)
fg_tab <- hr_row(fg, "Fine-Gray competing risk",
                 "Prostate-cancer death (subdistribution)", sum(dat$css_event))

# ---- Bootstrap confidence intervals for IPTW and calibrated estimates
boot_stat <- function(data, idx) {
  s <- data[idx, ]
  out <- rep(NA_real_, 4)
  try({
    p  <- glm(ps_form, data = s, family = binomial())$fitted.values
    ww <- ifelse(s$rp == 1, 1 / p, 1 / (1 - p))
    ww <- pmin(ww, quantile(ww, 0.99))
    out[1] <- coef(coxph(cox_trt("os_event"),  data = s, weights = ww))["rp"]
    out[2] <- coef(coxph(cox_trt("css_event"), data = s, weights = ww))["rp"]
    out[3] <- coef(coxph(cox_trt("oc_event"),  data = s, weights = ww))["rp"]
    out[4] <- coef(coxph(cox_adj("css_event"), data = s))["rp"] -
              coef(coxph(cox_adj("oc_event"),  data = s))["rp"]
  }, silent = TRUE)
  out[!is.finite(out) | abs(out) > 4] <- NA_real_
  out
}
bt <- boot(dat, boot_stat, R = N_BOOT)
bci <- function(k) {
  v <- bt$t[, k]; v <- v[is.finite(v)]
  c(exp(quantile(v, 0.025)), exp(quantile(v, 0.975)),
    max(2 * min(mean(v > 0), mean(v < 0)), 1 / length(v)))
}
iptw_tab <- iptw_pt
for (k in 1:3) {
  ci <- bci(k)
  iptw_tab$lower[k] <- ci[1]; iptw_tab$upper[k] <- ci[2]; iptw_tab$p[k] <- ci[3]
}

negctrl <- bind_rows(adj_tab, iptw_tab, psm_tab, fg_tab) %>%
  mutate(across(c(HR, lower, upper), ~ round(.x, 3)), p = round(p, 4))
print(as.data.frame(negctrl))
write_csv(negctrl, paste0(TAB, "N1_Table_NegativeControl.csv"))

# ============================================================
# B. Negative-control calibration
#   The calibrated estimate is the cancer-specific log HR minus the negative-control log HR.
#   References: Schuemie et al., Statistics in Medicine (2014); Arnold and Ercumen, JAMA (2016).
# ============================================================

cat("\n========== B. Negative-control calibration ==========\n")

b_css <- coef(coxph(cox_adj("css_event"), data = dat))["rp"]
b_oc  <- coef(coxph(cox_adj("oc_event"),  data = dat))["rp"]
cal   <- bci(4)
calib <- tibble(quantity = "Cancer-specific survival, calibrated against the negative control",
                HR = round(exp(b_css - b_oc), 3),
                lower = round(cal[1], 3), upper = round(cal[2], 3))
print(as.data.frame(calib))
write_csv(calib, paste0(TAB, "N1_Table_Calibrated.csv"))

# ============================================================
# C. E-values
#   VanderWeele and Ding, Annals of Internal Medicine (2017). For rare outcomes, the HR may approximate the RR.
# ============================================================

cat("\n========== C. E-values ==========\n")

evalue <- function(x) { rr <- ifelse(x < 1, 1 / x, x); rr + sqrt(rr * (rr - 1)) }
pick <- function(est, out) negctrl %>% filter(estimator == est, outcome == out)

e_tab <- bind_rows(
  pick("Multivariable adjustment", "Overall survival")         %>% mutate(estimate = "Overall survival, adjusted"),
  pick("Multivariable adjustment", "Cancer-specific survival") %>% mutate(estimate = "Cancer-specific survival, adjusted"),
  pick("1:1 PS matching", "Overall survival")                  %>% mutate(estimate = "Overall survival, matched"),
  pick("1:1 PS matching", "Cancer-specific survival")          %>% mutate(estimate = "Cancer-specific survival, matched")
) %>%
  transmute(estimate, HR = round(HR, 2), ci_limit = round(upper, 2),
            E_value_point = round(evalue(HR), 2),
            E_value_ci    = ifelse(upper >= 1, 1.00, round(evalue(upper), 2)))
print(as.data.frame(e_tab))
write_csv(e_tab, paste0(TAB, "N1_Table_Evalues.csv"))

# ============================================================
# D. Landmark survival analyses
# Survival time is measured from diagnosis.
# ============================================================

cat("\n========== D. Landmark analyses ==========\n")

dat$ttt <- suppressWarnings(as.numeric(
  as.character(dat$time_from_diagnosis_to_treatment_in_days_recode)))
ttt_tab <- dat %>% group_by(treatment) %>%
  summarise(n_known = sum(!is.na(ttt)),
            q25 = quantile(ttt, .25, na.rm = TRUE),
            median = median(ttt, na.rm = TRUE),
            q75 = quantile(ttt, .75, na.rm = TRUE))
print(as.data.frame(ttt_tab))
write_csv(ttt_tab, paste0(TAB, "N1_Table_TimeToTreatment.csv"))

lm_tab <- map_dfr(c(0, 3, 6, 9, 12), function(lm) {
  s <- dat %>% filter(survival_months_num > lm) %>%
    mutate(t_lm = survival_months_num - lm)
  f <- coxph(as.formula(paste("Surv(t_lm, os_event) ~ rp +", rhs)), data = s)
  hr_row(f, "Landmark", sprintf("%d months", lm), sum(s$os_event)) %>%
    mutate(n = nrow(s))
})
print(as.data.frame(lm_tab %>% mutate(across(c(HR, lower, upper), ~ round(.x, 3)))))
write_csv(lm_tab, paste0(TAB, "N1_Table_Landmark_OS.csv"))

# ============================================================
# E. Median follow-up estimated using reverse Kaplan-Meier
# ============================================================

cat("\n========== E. Reverse Kaplan-Meier follow-up ==========\n")

rev_km <- function(df) {
  f <- survfit(Surv(survival_months_num, 1 - os_event) ~ 1, data = df)
  unname(quantile(f, probs = 0.5)$quantile)
}
fu_tab <- tibble(group = c("RP", "RT", "Overall"),
                 median_followup_months = c(rev_km(filter(dat, treatment == "RP")),
                                            rev_km(filter(dat, treatment == "RT")),
                                            rev_km(dat)))
print(as.data.frame(fu_tab))
write_csv(fu_tab, paste0(TAB, "N1_Table_FollowUp_reverseKM.csv"))

# ============================================================
# F. Staging-source assessment, treatment coding summaries, and treatment-group profile.
# SEER EOD 2018 combines clinical and pathological staging information; pathological
# information takes precedence when available. See the NCI EOD 2018 coding instructions.
# ============================================================

cat("\n========== F. Staging-source assessment and treatment coding ==========\n")

dat <- dat %>%
  mutate(has_path_grade = !str_detect(
    as.character(gleason_score_pathological_recode_2010),
    "No prostatectomy|Not applicable|Not documented"))

pct <- function(x, g) round(mean(x[dat$treatment == g]) * 100, 1)
tpct <- function(lv, g) round(mean(dat$t_group[dat$treatment == g] %in% lv) * 100, 1)

rp_both <- dat %>% filter(treatment == "RP", has_path_grade) %>%
  mutate(cg = as.numeric(str_extract(as.character(gleason_score_clinical_recode_2010), "\\d+")),
         pg = as.numeric(str_extract(as.character(gleason_score_pathological_recode_2010), "\\d+"))) %>%
  filter(!is.na(cg), !is.na(pg))
sysno <- dat$rx_summ_systemic_sur_seq_2007 == "No systemic therapy and/or surgical procedures"

audit <- tibble(
  indicator = c("Pathological Gleason grade on file (%)",
                paste0("EOD 2018 ", c("T1", "T2", "T3", "T3b", "T4"), " (%)"),
                "EOD 2018 T3-T4 (%)",
                "Grade upgraded at pathology (%)",
                "Grade unchanged (%)",
                "Grade downgraded at pathology (%)",
                "Recorded as receiving no systemic therapy (%)"),
  RT = c(pct(dat$has_path_grade, "RT"),
         sapply(c("T1", "T2", "T3", "T3b", "T4"), tpct, g = "RT"),
         tpct(c("T3", "T3b", "T4"), "RT"), NA, NA, NA, pct(sysno, "RT")),
  RP = c(pct(dat$has_path_grade, "RP"),
         sapply(c("T1", "T2", "T3", "T3b", "T4"), tpct, g = "RP"),
         tpct(c("T3", "T3b", "T4"), "RP"),
         round(mean(rp_both$pg >  rp_both$cg) * 100, 1),
         round(mean(rp_both$pg == rp_both$cg) * 100, 1),
         round(mean(rp_both$pg <  rp_both$cg) * 100, 1),
         pct(sysno, "RP")))
print(as.data.frame(audit))
write_csv(audit, paste0(TAB, "N1_Table_StagingAudit.csv"))

cat("\nSurgery codes recorded in the RT group:\n")
print(dat %>% filter(treatment == "RT") %>%
        count(rx_summ_surg_prim_site_1998_2022) %>% arrange(desc(n)))
cat("\nRadiation codes recorded in the RP group:\n")
print(dat %>% filter(treatment == "RP") %>%
        count(radiation_recode) %>% arrange(desc(n)))

grad <- full %>% group_by(treatment) %>%
  summarise(n = n(),
            deaths = sum(os_event),
            mortality_pct   = round(mean(os_event) * 100, 1),
            pct_age_under65 = round(mean(age_group == "<65") * 100, 1)) %>%
  arrange(mortality_pct)
print(as.data.frame(grad))
write_csv(grad, paste0(TAB, "N1_Table_FitnessGradient.csv"))

# ---- Compare covariate balance under the primary and alternative matching orders
mo_alt <- matchit(ps_form, data = dat, method = "nearest", distance = "glm",
                  link = "logit", caliper = 0.2, std.caliper = TRUE,
                  m.order = "largest", replace = FALSE)
smd_of <- function(obj) {
  s <- summary(obj, standardize = TRUE)$sum.matched
  abs(s[rownames(s) != "distance", "Std. Mean Diff."])
}
bal <- tibble(term = names(smd_of(mo)),
              smd_specification_used = round(smd_of(mo), 3),
              smd_alternative        = round(smd_of(mo_alt), 3))
print(as.data.frame(bal))
write_csv(bal, paste0(TAB, "N1_Table_Balance.csv"))

alt <- match.data(mo_alt)
alt_nc <- hr_row(coxph(cox_trt("oc_event"), data = alt),
                 "1:1 PS matching (alternative order)",
                 "Other-cause death (negative control)", sum(alt$oc_event))
print(as.data.frame(alt_nc))
write_csv(alt_nc, paste0(TAB, "N1_Table_NegativeControl_altMatch.csv"))

cat("\n========== Analysis complete ==========\n")
