# ============================================================
# 03_survival_analysis.R
# Survival, treatment-effect, interaction, and competing-risk analyses
# for the N1M0 prostate cancer cohort. The reference group is RT.
# ============================================================

suppressWarnings(suppressMessages({
  library(survival)
  library(survminer)
  library(broom)
  library(cmprsk)
  library(dplyr)
  library(readr)
  library(ggplot2)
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
    chemo = factor(chemo, levels = c("No/Unknown","Yes")),
    strat_t = factor(strat_t, levels = c("T1-T2","T3-T4")),
    strat_gs = factor(strat_gs, levels = c("GS<=8","GS9-10"))
  )
}

dir.create("03_tables", showWarnings = FALSE, recursive = TRUE)
dir.create("04_figures", showWarnings = FALSE, recursive = TRUE)
dat_m <- setfac(readRDS(file.path("02_derived_data", "analysis_dat_N1M0_after_PSM_final.rds")))
dat_f <- setfac(readRDS(file.path("02_derived_data", "analysis_dat_N1M0.rds")))

covs     <- "age_group + race + marital + year + psa_group + gleason_group + t_group + chemo"
covs_not <- "age_group + race + marital + year + psa_group + gleason_group + chemo"   # drop t_group
covs_nogs<- "age_group + race + marital + year + psa_group + t_group + chemo"          # drop gleason

hr_row <- function(model, term = "treatmentRP") {
  tidy(model, exponentiate = TRUE, conf.int = TRUE) %>% filter(term == !!term)
}

# robustly pull the LRT p-value from an anova(coxph, coxph) result
get_lrt_p <- function(a) {
  pcol <- grep("^Pr", colnames(a), value = TRUE)
  if (length(pcol) == 0) return(NA_real_)
  v <- a[[pcol[1]]]
  v[length(v)]
}

## ---------- 1. KM figures on matched cohort + log-rank ----------
fit_os <- survfit(Surv(survival_months_num, os_event) ~ treatment, data = dat_m)
lr_os <- survdiff(Surv(survival_months_num, os_event) ~ treatment, data = dat_m)
pdf(file.path("04_figures", "N1_Figure1_KM_OS_overall_PSM.pdf"), width = 8, height = 7)
print(ggsurvplot(fit_os, data = dat_m, pval = TRUE, conf.int = TRUE, risk.table = TRUE,
                 risk.table.height = 0.25, xlab = "Months since diagnosis",
                 ylab = "Overall survival", legend.title = "Local therapy",
                 legend.labs = c("RT","RP")))
dev.off()

fit_css <- survfit(Surv(survival_months_num, css_event) ~ treatment, data = dat_m)
pdf(file.path("04_figures", "N1_Figure2_KM_CSS_overall_PSM.pdf"), width = 8, height = 7)
print(ggsurvplot(fit_css, data = dat_m, pval = TRUE, conf.int = TRUE, risk.table = TRUE,
                 risk.table.height = 0.25, xlab = "Months since diagnosis",
                 ylab = "Cancer-specific survival", legend.title = "Local therapy",
                 legend.labs = c("RT","RP")))
dev.off()

for (s in c("T1-T2","T3-T4")) {
  d <- droplevels(subset(dat_m, strat_t == s))
  if (nrow(d) < 20 || length(unique(d$treatment)) < 2) next
  fit <- survfit(Surv(survival_months_num, os_event) ~ treatment, data = d)
  pdf(file.path("04_figures", paste0("N1_Figure3_KM_OS_", gsub("[^A-Za-z0-9]","", s), "_PSM.pdf")), width = 8, height = 7)
  print(ggsurvplot(fit, data = d, pval = TRUE, conf.int = TRUE, risk.table = TRUE,
                   risk.table.height = 0.25, title = paste("OS -", s),
                   xlab = "Months", ylab = "Overall survival",
                   legend.title = "Tx", legend.labs = c("RT","RP")))
  dev.off()
}

## ---------- 2. Treatment effect: 3 estimators (OS & CSS) ----------
# (a) PSM matched, treatment-only (balance already achieved)
cox_os_m  <- coxph(Surv(survival_months_num, os_event)  ~ treatment, data = dat_m)
cox_css_m <- coxph(Surv(survival_months_num, css_event) ~ treatment, data = dat_m)

# (b) Full cohort, multivariable-adjusted (primary adjusted estimate)
cox_os_f  <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment + ", covs)),  data = dat_f)
cox_css_f <- coxph(as.formula(paste0("Surv(survival_months_num, css_event) ~ treatment + ", covs)), data = dat_f)
write_csv(tidy(cox_os_f,  exponentiate = TRUE, conf.int = TRUE), file.path("03_tables", "N1_Table_Cox_OS_FULL_adj.csv"))
write_csv(tidy(cox_css_f, exponentiate = TRUE, conf.int = TRUE), file.path("03_tables", "N1_Table_Cox_CSS_FULL_adj.csv"))

# (c) IPTW (ATE, trimmed) full cohort, treatment-only weighted Cox
psm <- glm(treatment ~ age_group + race + marital + year + psa_group + gleason_group + t_group + chemo,
           data = dat_f, family = binomial)
ps <- predict(psm, type = "response")
dat_f$w <- ifelse(dat_f$treatment == "RP", 1/ps, 1/(1-ps))
dat_f$w <- pmin(dat_f$w, quantile(dat_f$w, 0.99, na.rm = TRUE))
cox_os_iptw  <- coxph(Surv(survival_months_num, os_event)  ~ treatment, data = dat_f, weights = w, robust = TRUE)
cox_css_iptw <- coxph(Surv(survival_months_num, css_event) ~ treatment, data = dat_f, weights = w, robust = TRUE)

estimators <- bind_rows(
  hr_row(cox_os_m)   %>% mutate(outcome = "OS",  method = "PSM matched (crude)"),
  hr_row(cox_os_f)   %>% mutate(outcome = "OS",  method = "Full cohort adjusted"),
  hr_row(cox_os_iptw)%>% mutate(outcome = "OS",  method = "IPTW (ATE, trimmed)"),
  hr_row(cox_css_m)   %>% mutate(outcome = "CSS", method = "PSM matched (crude)"),
  hr_row(cox_css_f)   %>% mutate(outcome = "CSS", method = "Full cohort adjusted"),
  hr_row(cox_css_iptw)%>% mutate(outcome = "CSS", method = "IPTW (ATE, trimmed)")
) %>% select(outcome, method, estimate, conf.low, conf.high, p.value)
write_csv(estimators, file.path("03_tables", "N1_Table_TreatmentEffect_3methods.csv"))
cat("\n========== RP vs RT treatment effect (3 estimators) ==========\n")
print(as.data.frame(estimators), digits = 3)

## ---------- 3. Interaction: treatment x stratum (full cohort, adjusted) ----------
cox_os_t   <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment + strat_t + ", covs_not)), data = dat_f)
cox_os_tix <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment*strat_t + ", covs_not)), data = dat_f)
lrt_os_t <- anova(cox_os_t, cox_os_tix, test = "LRT")
write_csv(tidy(cox_os_tix, exponentiate = TRUE, conf.int = TRUE), file.path("03_tables", "N1_Table_Cox_OS_interaction_T.csv"))

cox_css_t   <- coxph(as.formula(paste0("Surv(survival_months_num, css_event) ~ treatment + strat_t + ", covs_not)), data = dat_f)
cox_css_tix <- coxph(as.formula(paste0("Surv(survival_months_num, css_event) ~ treatment*strat_t + ", covs_not)), data = dat_f)
lrt_css_t <- anova(cox_css_t, cox_css_tix, test = "LRT")
write_csv(tidy(cox_css_tix, exponentiate = TRUE, conf.int = TRUE), file.path("03_tables", "N1_Table_Cox_CSS_interaction_T.csv"))

cox_os_g   <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment + strat_gs + ", covs_nogs)), data = dat_f)
cox_os_gix <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment*strat_gs + ", covs_nogs)), data = dat_f)
lrt_os_g <- anova(cox_os_g, cox_os_gix, test = "LRT")
write_csv(tidy(cox_os_gix, exponentiate = TRUE, conf.int = TRUE), file.path("03_tables", "N1_Table_Cox_OS_interaction_GS.csv"))

p_os_t  <- get_lrt_p(lrt_os_t)
p_css_t <- get_lrt_p(lrt_css_t)
p_os_g  <- get_lrt_p(lrt_os_g)
write_csv(data.frame(
  interaction = c("OS: treatment x (T1-2 vs T3-4)",
                  "CSS: treatment x (T1-2 vs T3-4)",
                  "OS: treatment x (GS<=8 vs 9-10)"),
  LRT_p = c(p_os_t, p_css_t, p_os_g)
), file.path("03_tables", "N1_Table_Interaction_LRT_p.csv"))
cat("\n=== Interaction LRT p-values (full cohort, adjusted) ===\n")
cat("OS  treatment x (T1-2 vs T3-4):", signif(p_os_t, 4), "\n")
cat("CSS treatment x (T1-2 vs T3-4):", signif(p_css_t, 4), "\n")
cat("OS  treatment x (GS<=8 vs 9-10):", signif(p_os_g, 4), "\n")

## ---------- 4. Fine-Gray competing risk (full cohort) ----------
fg_tab <- tryCatch({
  cc <- complete.cases(dat_f[, c("survival_months_num","fg_status","treatment",
                                 "age_group","race","marital","year","psa_group","gleason_group","t_group","chemo")])
  d <- dat_f[cc, ]
  X <- model.matrix(as.formula(paste0("~ treatment + ", covs)), data = d)[, -1, drop = FALSE]
  keep <- apply(X, 2, function(z) length(unique(z)) > 1)
  X <- X[, keep, drop = FALSE]
  fg <- crr(ftime = d$survival_months_num, fstatus = d$fg_status, cov1 = X, failcode = 1, cencode = 0)
  fg_s <- summary(fg)
  data.frame(variable = rownames(fg_s$coef),
             sHR = fg_s$conf.int[, 1], lower = fg_s$conf.int[, 3],
             upper = fg_s$conf.int[, 4], p = fg_s$coef[, 5])
}, error = function(e) { cat("Fine-Gray error:", conditionMessage(e), "\n"); NULL })
if (!is.null(fg_tab)) {
  write_csv(fg_tab, file.path("03_tables", "N1_Table_FineGray_CSS_FULL.csv"))
  cat("\n=== Fine-Gray sHR (treatment rows) ===\n")
  print(fg_tab[grep("treatment", fg_tab$variable), ])
}

## ---------- 5. Stratified adjusted HRs -> forest table ----------
strat_rows <- list()
for (s in levels(dat_f$strat_t)) {
  d <- droplevels(subset(dat_f, strat_t == s))
  if (sum(d$os_event) < 10 || length(unique(d$treatment)) < 2) next
  m_os  <- coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment + ", covs_not)), data = d)
  m_css <- tryCatch(coxph(as.formula(paste0("Surv(survival_months_num, css_event) ~ treatment + ", covs_not)), data = d), error = function(e) NULL)
  so <- summary(m_os)
  row <- data.frame(stratum = paste0("T:", s), n = nrow(d), os_events = sum(d$os_event),
                    OS_HR = so$conf.int["treatmentRP","exp(coef)"],
                    OS_low = so$conf.int["treatmentRP","lower .95"],
                    OS_high = so$conf.int["treatmentRP","upper .95"],
                    OS_p = so$coefficients["treatmentRP","Pr(>|z|)"])
  if (!is.null(m_css)) {
    sc <- summary(m_css)
    row$CSS_HR <- sc$conf.int["treatmentRP","exp(coef)"]
    row$CSS_low <- sc$conf.int["treatmentRP","lower .95"]
    row$CSS_high <- sc$conf.int["treatmentRP","upper .95"]
    row$CSS_p <- sc$coefficients["treatmentRP","Pr(>|z|)"]
  }
  strat_rows[[paste0("T_",s)]] <- row
}
strat_tab <- bind_rows(strat_rows)
write_csv(strat_tab, file.path("03_tables", "N1_Table_Stratified_OS_CSS.csv"))
cat("\n=== Adjusted HR of RP vs RT within T strata (full cohort) ===\n"); print(strat_tab)

## ---------- 6. Subgroup forest (OS, adjusted RP effect, full cohort) ----------
base_covs <- c("age_group","race","marital","year","psa_group","gleason_group","t_group","chemo")
run_sub <- function(d, var, lev) {
  s <- droplevels(d[!is.na(d[[var]]) & d[[var]] == lev, ])
  if (length(unique(s$treatment)) < 2 || sum(s$os_event) < 10) return(NULL)
  use <- setdiff(base_covs, var)                    # never adjust for the subgrouping var
  if (var == "strat_t") use <- setdiff(use, "t_group")   # strat_t collinear with t_group
  cc <- paste(use, collapse = " + ")
  f <- tryCatch(coxph(as.formula(paste0("Surv(survival_months_num, os_event) ~ treatment + ", cc)), data = s),
                error = function(e) NULL)
  if (is.null(f)) return(NULL)
  ss <- summary(f)
  if (!"treatmentRP" %in% rownames(ss$conf.int)) return(NULL)
  data.frame(subgroup = var, level = lev, n = nrow(s), events = sum(s$os_event),
             HR = ss$conf.int["treatmentRP","exp(coef)"],
             lower = ss$conf.int["treatmentRP","lower .95"],
             upper = ss$conf.int["treatmentRP","upper .95"],
             p = ss$coefficients["treatmentRP","Pr(>|z|)"])
}
subs <- list(age_group = c("<65","65-74",">=75"),
             psa_group = c("<=20","20-100",">100"),
             gleason_group = c("<=7","8","9-10"),
             strat_t = c("T1-T2","T3-T4"),
             chemo = c("No/Unknown","Yes"))
fr <- list()
for (v in names(subs)) for (l in subs[[v]]) fr[[paste(v,l)]] <- run_sub(dat_f, v, l)
forest <- bind_rows(fr)
write_csv(forest, file.path("03_tables", "N1_Table_Subgroup_Forest_OS.csv"))
if (nrow(forest) > 0) {
  forest$label <- paste0(forest$subgroup, ":", forest$level, " (n=", forest$n, ", e=", forest$events, ")")
  forest$label <- factor(forest$label, levels = rev(forest$label))
  pdf(file.path("04_figures", "N1_Figure4_Forest_OS.pdf"), width = 9, height = 8)
  print(ggplot(forest, aes(HR, label)) + geom_point(size = 3) +
          geom_errorbarh(aes(xmin = lower, xmax = upper), height = .2) +
          geom_vline(xintercept = 1, linetype = "dashed") + scale_x_log10() +
          labs(x = "Adjusted HR for OS (RP vs RT)", y = "",
               title = "N1M0 prostate cancer: RP vs RT by subgroup (full-cohort adjusted)") +
          theme_bw(base_size = 12))
  dev.off()
}

## ---------- Headline ----------
cat("\n========== HEADLINE ==========\n")
cat("Matched cohort: n =", nrow(dat_m), "| OS events =", sum(dat_m$os_event),
    "| CSS events =", sum(dat_m$css_event), "\n")
cat("Full RP/RT cohort: n =", nrow(dat_f), "| OS events =", sum(dat_f$os_event),
    "| CSS events =", sum(dat_f$css_event), "\n")
cat("Log-rank OS (matched) p =", signif(1 - pchisq(lr_os$chisq, length(lr_os$n) - 1), 4), "\n\n")
print(as.data.frame(estimators), digits = 3)
cat("\nN1 survival analysis finished.\n")
