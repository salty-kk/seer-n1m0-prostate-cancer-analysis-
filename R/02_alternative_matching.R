# ============================================================
# 02_alternative_matching.R
# Baseline Table 1 (RP vs RT) + propensity score matching.
# Exposure: treatment (RT = reference, RP = comparison).
# 1:1 nearest-neighbour PS matching, caliper 0.2 on logit PS.
# Unknown PSA/Gleason kept as explicit categories (no case loss).
# ============================================================

suppressWarnings(suppressMessages({
  library(tidyverse)
  library(tableone)
  library(MatchIt)
  library(cobalt)
}))

setfac <- function(d) {
  d %>% mutate(
    treatment = factor(treatment, levels = c("RT", "RP")),
    age_group = factor(age_group, levels = c("<65", "65-74", ">=75")),
    race      = factor(race, levels = c("White","Black","Other/Unknown")),
    marital   = factor(marital, levels = c("Married","Unmarried","Unknown")),
    year      = factor(year),
    t_group   = factor(t_group, levels = c("T1","T2","T3","T3b","T4")),
    psa_group = factor(psa_group, levels = c("<=20","20-100",">100","Unknown")),
    gleason_group = factor(gleason_group, levels = c("<=7","8","9-10","Unknown")),
    chemo     = factor(chemo, levels = c("No/Unknown","Yes")),
    strat_t   = factor(strat_t, levels = c("T1-T2","T3-T4")),
    strat_gs  = factor(strat_gs, levels = c("GS<=8","GS9-10"))
  )
}

dir.create("03_tables", showWarnings = FALSE, recursive = TRUE)
dir.create("04_figures", showWarnings = FALSE, recursive = TRUE)
dat <- setfac(readRDS(file.path("02_derived_data", "analysis_dat_N1M0.rds")))

vars <- c("age_group","race","marital","year","psa_group","gleason_group",
          "t_group","chemo","strat_t","strat_gs")

# ---- Table 1 by treatment (before matching) ----
t1 <- CreateTableOne(vars = vars, strata = "treatment",
                     data = dat, factorVars = vars, addOverall = TRUE)
write.csv(print(t1, showAllLevels = TRUE, smd = TRUE, printToggle = FALSE),
          file.path("03_tables", "N1_Table1_by_treatment_prePSM.csv"))
cat("\n===== Table1 by treatment (pre-PSM) =====\n")
print(t1, showAllLevels = TRUE, smd = TRUE)

# ---- PSM: RP vs RT ----
# only the matching covariates + survival vars must be complete;
# strat_t / strat_gs are derived stratifiers, NOT match covariates,
# so they must NOT be required non-missing here (avoids dropping
# unknown-Gleason patients and biasing the matched set).
ps_vars <- c("treatment","age_group","race","marital","year",
             "psa_group","gleason_group","t_group","chemo",
             "survival_months_num","os_event","css_event","fg_status")
dat_ps <- dat[complete.cases(dat[, ps_vars]), ]
cat("\nComplete-case n for PSM:", nrow(dat_ps), "\n")

set.seed(20240617)
m.out <- matchit(
  treatment ~ age_group + race + marital + year +
    psa_group + gleason_group + t_group + chemo,
  data = dat_ps,
  method = "nearest",
  distance = "glm",
  caliper = 0.2,
  std.caliper = TRUE,
  m.order = "largest",
  ratio = 1,
  replace = FALSE
)
print(summary(m.out))

dat_m <- match.data(m.out)
write_csv(dat_m, file.path("02_derived_data", "analysis_dat_N1M0_after_PSM_alternative.csv"))
saveRDS(dat_m, file.path("02_derived_data", "analysis_dat_N1M0_after_PSM_alternative.rds"))

# balance table after PSM
tab_after <- CreateTableOne(
  vars = c("age_group","race","marital","year","psa_group","gleason_group",
           "t_group","chemo"),
  strata = "treatment", data = dat_m, test = FALSE
)
write.csv(print(tab_after, smd = TRUE, printToggle = FALSE),
          file.path("03_tables", "N1_Table1_after_PSM_alternative.csv"))

pdf(file.path("04_figures", "N1_Love_plot_after_PSM_alternative.pdf"), width = 8, height = 7)
print(love.plot(m.out, threshold = 0.1, abs = TRUE))
dev.off()

cat("\n===== Matched n by treatment =====\n"); print(table(dat_m$treatment))
cat("\n===== Matched OS events =====\n"); print(table(dat_m$treatment, dat_m$os_event))
cat("\n===== Matched CSS events =====\n"); print(table(dat_m$treatment, dat_m$css_event))
cat("\n===== Matched strat_t x treatment =====\n"); print(table(dat_m$strat_t, dat_m$treatment))
cat("\nN1 Table1 + PSM finished.\n")
