# ============================================================
# 05_manuscript_figures.R
# Generate the study flowchart, matched-cohort survival figures, and subgroup forest plot.
#   Fig 1: study flowchart
#   Fig 2: 2x2 KM composite (OS, CSS, OS|T1-2, OS|T3-4) - matched cohort
#   Fig 3: subgroup forest (OS, RP vs RT)
# Exports 300-dpi TIFF (LZW) + PDF.
# ============================================================

suppressWarnings(suppressMessages({
  library(survival); library(survminer); library(ggplot2); library(dplyr); library(readr)
}))

dir.create("03_tables", showWarnings = FALSE, recursive = TRUE)
dir.create("04_figures", showWarnings = FALSE, recursive = TRUE)
dat_m <- readRDS(file.path("02_derived_data", "analysis_dat_N1M0_after_PSM_final.rds"))
dat_m$treatment <- factor(dat_m$treatment, levels = c("RT","RP"))
dat_m$strat_t   <- factor(dat_m$strat_t, levels = c("T1-T2","T3-T4"))
d_t12 <- droplevels(subset(dat_m, strat_t == "T1-T2"))
d_t34 <- droplevels(subset(dat_m, strat_t == "T3-T4"))

pal <- c("#3C5488", "#E64B35")  # RT navy, RP red
opts <- function(fit, d, ylab, ttl) {
  ggsurvplot(fit, data = d, pval = TRUE, pval.size = 4.2, conf.int = TRUE,
             risk.table = TRUE, risk.table.height = 0.26, risk.table.fontsize = 3.2,
             palette = pal, legend.title = "", legend.labs = c("RT","RP"),
             xlab = "Months since diagnosis", ylab = ylab, title = ttl,
             ggtheme = theme_classic(base_size = 12), censor.size = 2)
}

# explicit literal formulas at top level (avoids survminer re-eval bug)
fit_os  <- survfit(Surv(survival_months_num, os_event)  ~ treatment, data = dat_m)
fit_css <- survfit(Surv(survival_months_num, css_event) ~ treatment, data = dat_m)
fit_t12 <- survfit(Surv(survival_months_num, os_event)  ~ treatment, data = d_t12)
fit_t34 <- survfit(Surv(survival_months_num, os_event)  ~ treatment, data = d_t34)

p_os  <- opts(fit_os,  dat_m, "Overall survival",         "A  Overall survival")
p_css <- opts(fit_css, dat_m, "Cancer-specific survival", "B  Cancer-specific survival")
p_t12 <- opts(fit_t12, d_t12, "Overall survival",         "C  OS | T1-T2")
p_t34 <- opts(fit_t34, d_t34, "Overall survival",         "D  OS | T3-T4")

tiff(file.path("04_figures", "Figure2_KM_composite.tiff"), width = 12, height = 11, units = "in", res = 300, compression = "lzw")
arrange_ggsurvplots(list(p_os, p_css, p_t12, p_t34), ncol = 2, nrow = 2, print = TRUE)
dev.off()
pdf(file.path("04_figures", "Figure2_KM_composite.pdf"), width = 12, height = 11)
arrange_ggsurvplots(list(p_os, p_css, p_t12, p_t34), ncol = 2, nrow = 2, print = TRUE)
dev.off()

## ---- Fig 3: subgroup forest ----
fst <- read_csv(file.path("03_tables", "N1_Table_Subgroup_Forest_OS.csv"), show_col_types = FALSE)
nice <- c(age_group="Age", psa_group="PSA", gleason_group="Gleason", strat_t="T stage", chemo="Chemotherapy")
fst <- fst %>% mutate(grp = recode(subgroup, !!!nice),
                      label = paste0("  ", level, "  (n=", n, ", events=", events, ")"))
ord <- fst %>% group_by(grp) %>% summarise(.groups="drop")
fst$row <- factor(paste0(fst$grp, ":", fst$label), levels = rev(paste0(fst$grp, ":", fst$label)))
fp <- ggplot(fst, aes(HR, row)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = .25, colour = "#3C5488") +
  geom_point(size = 2.6, colour = "#E64B35") +
  scale_x_log10(breaks = c(0.25,0.5,1,2)) +
  labs(x = "Adjusted HR for OS (RP vs RT), log scale", y = NULL,
       title = "Subgroup analysis of overall survival (RP vs RT)") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(hjust = 0))
ggsave(file.path("04_figures", "Figure3_Forest_OS.tiff"), fp, width = 9, height = 7, dpi = 300, compression = "lzw")
ggsave(file.path("04_figures", "Figure3_Forest_OS.pdf"), fp, width = 9, height = 7)

## ---- Fig 1: flowchart ----
flow <- read_csv(file.path("03_tables", "N1_Table0_Flowchart.csv"), show_col_types = FALSE)
box <- function(x, y, w, h, txt, fill="#EEF2F7") {
  list(geom_rect(aes(xmin=x-w/2, xmax=x+w/2, ymin=y-h/2, ymax=y+h/2), fill=fill, colour="#3C5488"),
       annotate("text", x=x, y=y, label=txt, size=3.6))
}
steps <- flow$step; ns <- flow$n
labs <- paste0(steps, "\n(n = ", formatC(ns, format="d", big.mark=","), ")")
yseq <- seq(length(labs), 1)
fc <- ggplot() + xlim(0,10) + ylim(0.3, length(labs)+0.7)
for (i in seq_along(labs)) for (g in box(5, yseq[i], 8.6, 0.7, labs[i])) fc <- fc + g
for (i in 1:(length(labs)-1)) fc <- fc +
  annotate("segment", x=5, xend=5, y=yseq[i]-0.35, yend=yseq[i+1]+0.35,
           arrow=arrow(length=unit(0.18,"cm")), colour="#3C5488")
fc <- fc + theme_void() + ggtitle("Study flowchart")
ggsave(file.path("04_figures", "Figure1_Flowchart.tiff"), fc, width = 7.5, height = 8, dpi = 300, compression = "lzw")
ggsave(file.path("04_figures", "Figure1_Flowchart.pdf"), fc, width = 7.5, height = 8)

# PNG previews (for quick on-screen review)
png(file.path("04_figures", "Figure2_KM_composite.png"), width = 12, height = 11, units = "in", res = 130)
arrange_ggsurvplots(list(p_os, p_css, p_t12, p_t34), ncol = 2, nrow = 2, print = TRUE)
dev.off()
ggsave(file.path("04_figures", "Figure3_Forest_OS.png"), fp, width = 9, height = 7, dpi = 130)
ggsave(file.path("04_figures", "Figure1_Flowchart.png"), fc, width = 7.5, height = 8, dpi = 130)

cat("Figures written: Figure1_Flowchart, Figure2_KM_composite, Figure3_Forest_OS (TIFF+PDF+PNG)\n")
