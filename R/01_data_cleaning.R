# ============================================================
# 01_data_cleaning.R
# Construct the N1M0 prostate cancer cohort and derive analysis variables.
# Question: optimal local therapy of the primary -> RP vs RT,
#           with OS (primary) and CSS / competing-risk (secondary).
# Interaction stratifier kept COARSE (2 levels) on purpose:
#   - strat_t : T1-T2 vs T3-T4 (local tumor extent)
#   - strat_gs: GS<=8 vs GS9-10
# Reuses the raw SEER 2018-2022 file and existing variable logic.
# ============================================================

suppressWarnings(suppressMessages({
  library(tidyverse)
  library(janitor)
  library(readr)
}))

dir.create("02_derived_data", showWarnings = FALSE, recursive = TRUE)
dir.create("03_tables", showWarnings = FALSE, recursive = TRUE)
raw_file <- file.path("data", "seer_prostate_2018_2022.csv")
stopifnot(file.exists(raw_file))

df <- read_csv(raw_file, show_col_types = FALSE) %>% clean_names()

dat <- df %>%
  mutate(
    year = as.numeric(year_of_diagnosis),
    age = age_recode_with_1_year_olds_and_90,
    race = case_when(
      race_recode_w_b_ai_api == "White" ~ "White",
      race_recode_w_b_ai_api == "Black" ~ "Black",
      TRUE ~ "Other/Unknown"
    ),
    marital = case_when(
      marital_status_at_diagnosis == "Married (including common law)" ~ "Married",
      marital_status_at_diagnosis %in% c("Divorced","Separated","Single (never married)",
                                         "Widowed","Unmarried or Domestic Partner") ~ "Unmarried",
      TRUE ~ "Unknown"
    ),
    surgery_num = readr::parse_number(as.character(rx_summ_surg_prim_site_1998_2022)),
    radiation = radiation_recode,
    chemo = chemotherapy_recode_yes_no_unk,
    t_stage = derived_eod_2018_t_recode_2018,
    n_stage = derived_eod_2018_n_recode_2018,
    m_stage = derived_eod_2018_m_recode_2018,
    survival_months_num = suppressWarnings(readr::parse_number(as.character(survival_months))),
    vital_status = vital_status_recode_study_cutoff_used,
    css_raw = seer_cause_specific_death_classification,
    other_raw = seer_other_cause_of_death_classification,
    psa_num = suppressWarnings(parse_number(as.character(psa_prostatic_specific_antigen_lab_value_2018))),
    gleason_num = suppressWarnings(parse_number(as.character(gleason_score_clinical_recode_2010)))
  )

flow <- tibble(step = "Raw SEER case listing", n = nrow(dat))

dat <- dat %>% filter(year >= 2018, year <= 2022, sex == "Male")
flow <- bind_rows(flow, tibble(step = "Male, 2018-2022", n = nrow(dat)))

dat <- dat %>% filter(sequence_number == "One primary only")
flow <- bind_rows(flow, tibble(step = "One primary only", n = nrow(dat)))

dat <- dat %>% filter(n_stage == "N1", m_stage == "M0")
flow <- bind_rows(flow, tibble(step = "N1M0 (node+, no distant mets)", n = nrow(dat)))

dat <- dat %>% filter(!is.na(survival_months_num), survival_months_num > 0)
flow <- bind_rows(flow, tibble(step = "Valid survival time", n = nrow(dat)))

# ---- derived variables ----
rt_levels <- c(
  "Beam radiation",
  "Combination of beam with implants or isotopes",
  "Radioactive implants (includes brachytherapy) (1988+)",
  "Radiation, NOS  method or source not specified"
)

dat <- dat %>%
  mutate(
    rp = ifelse(surgery_num %in% c(50, 70, 80), 1, 0),
    rt = ifelse(radiation %in% rt_levels, 1, 0),
    treatment = case_when(
      rp == 1 & rt == 0 ~ "RP",
      rp == 0 & rt == 1 ~ "RT",
      rp == 1 & rt == 1 ~ "RP_RT",
      TRUE ~ "None_Other"
    ),
    age_group = case_when(
      age %in% c("35-39 years","40-44 years","45-49 years","50-54 years",
                 "55-59 years","60-64 years") ~ "<65",
      age %in% c("65-69 years","70-74 years") ~ "65-74",
      TRUE ~ ">=75"
    ),
    t_group = case_when(
      t_stage %in% c("T1","T1a","T1b","T1c") ~ "T1",
      t_stage %in% c("T2","T2a","T2b","T2c") ~ "T2",
      t_stage %in% c("T3","T3a") ~ "T3",
      t_stage %in% c("T3b") ~ "T3b",
      t_stage %in% c("T4","T4a","T4b") ~ "T4",
      TRUE ~ "TX/Unknown"
    ),
    strat_t = case_when(
      t_stage %in% c("T1","T1a","T1b","T1c","T2","T2a","T2b","T2c") ~ "T1-T2",
      t_stage %in% c("T3","T3a","T3b","T4","T4a","T4b") ~ "T3-T4",
      TRUE ~ NA_character_
    ),
    psa_group = case_when(
      is.na(psa_num) ~ "Unknown",
      psa_num <= 20 ~ "<=20",
      psa_num <= 100 ~ "20-100",
      TRUE ~ ">100"
    ),
    gleason_group = case_when(
      is.na(gleason_num) ~ "Unknown",
      gleason_num <= 7 ~ "<=7",
      gleason_num == 8 ~ "8",
      TRUE ~ "9-10"
    ),
    strat_gs = case_when(
      is.na(gleason_num) ~ NA_character_,
      gleason_num <= 8 ~ "GS<=8",
      TRUE ~ "GS9-10"
    ),
    chemo = ifelse(chemo == "Yes", "Yes", "No/Unknown"),
    os_event = ifelse(vital_status == "Dead", 1, 0),
    css_event = ifelse(css_raw == "Dead (attributable to this cancer dx)", 1, 0),
    fg_status = case_when(
      css_raw == "Dead (attributable to this cancer dx)" ~ 1,
      other_raw == "Dead (attributable to causes other than this cancer dx)" ~ 2,
      TRUE ~ 0
    )
  )

# exclude unstageable local tumour (T cannot be classified) -> cleaner models
dat <- dat %>% filter(!t_group %in% c("TX/Unknown"))
flow <- bind_rows(flow, tibble(step = "Known T stage (exclude TX/Unknown)", n = nrow(dat)))

# full N1M0 (all treatment categories) for sensitivity
saveRDS(dat, file.path("02_derived_data", "analysis_dat_N1M0_full.rds"))
write_csv(dat, file.path("02_derived_data", "analysis_dat_N1M0_full.csv"))

# main comparison cohort: RP-only vs RT-only
cmp <- dat %>% filter(treatment %in% c("RP", "RT"))
flow <- bind_rows(flow, tibble(step = "RP-only or RT-only (main cohort)", n = nrow(cmp)))

saveRDS(cmp, file.path("02_derived_data", "analysis_dat_N1M0.rds"))
write_csv(cmp, file.path("02_derived_data", "analysis_dat_N1M0.csv"))
write_csv(flow, file.path("03_tables", "N1_Table0_Flowchart.csv"))

cat("\n========== FLOWCHART ==========\n"); print(flow)
cat("\n===== treatment (main cohort) =====\n"); print(table(cmp$treatment))
cat("\n===== OS events by treatment =====\n"); print(table(cmp$treatment, cmp$os_event))
cat("\n===== CSS events by treatment =====\n"); print(table(cmp$treatment, cmp$css_event))
cat("\n===== strat_t x treatment =====\n"); print(table(cmp$strat_t, cmp$treatment, useNA = "ifany"))
cat("\n===== strat_gs x treatment =====\n"); print(table(cmp$strat_gs, cmp$treatment, useNA = "ifany"))
cat("\nN1 cleaning finished.\n")
