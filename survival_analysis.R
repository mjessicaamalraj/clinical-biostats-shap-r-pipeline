#!/usr/bin/env Rscript
# =============================================================================
# survival_analysis.R  --  R cross-check of the Python (lifelines) survival analysis
#
# Uses R's native `survival` and `survminer` packages on the SAME cohort file
# (breast_cancer_cohort.csv) written by Clinical_Biostats_SHAP_Pipeline.ipynb.
#
# Usage:   Rscript survival_analysis.R [cohort_csv] [output_dir]
# Output:  r_km_by_stage.png, r_km_by_arm.png, r_cox_forest.png,
#          r_cox_hazard_ratios.csv  (hazard ratios + 95% CI for the Python comparison)
# =============================================================================

required <- c("survival", "survminer", "ggplot2")
missing  <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  message("Installing missing packages: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
})

# ---- 1. Load data ------------------------------------------------------------
args    <- commandArgs(trailingOnly = TRUE)
infile  <- if (length(args) >= 1) args[1] else "breast_cancer_cohort.csv"
outdir  <- if (length(args) >= 2) args[2] else dirname(normalizePath(infile))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

df <- read.csv(infile, stringsAsFactors = FALSE, check.names = FALSE)
df$stage         <- factor(df$stage, levels = c("I", "II", "III"))
df$treatment_arm <- factor(df$treatment_arm,
                           levels = c("Standard chemo", "Chemo + targeted"))
cat(sprintf("Loaded %d patients | %d events (%.1f%%)\n",
            nrow(df), sum(df$event), 100 * mean(df$event)))

save_surv_plot <- function(p, filename, width = 9, height = 7) {
  png(file.path(outdir, filename), width = width, height = height, units = "in", res = 150)
  print(p)
  dev.off()
}

# ---- 2. Kaplan-Meier by stage (log-rank test) --------------------------------
cat("\n=== Kaplan-Meier by clinical stage ===\n")
fit_stage <- survfit(Surv(time_months, event) ~ stage, data = df)
print(fit_stage)
lr_stage <- survdiff(Surv(time_months, event) ~ stage, data = df)
print(lr_stage)
p_stage <- 1 - pchisq(lr_stage$chisq, df = length(lr_stage$n) - 1)
cat(sprintf("Log-rank p-value (stage): %.4g\n", p_stage))

g1 <- ggsurvplot(fit_stage, data = df, pval = TRUE, conf.int = TRUE,
                 risk.table = TRUE, risk.table.height = 0.25,
                 xlab = "Time (months)", ylab = "Overall survival probability",
                 legend.title = "Stage", legend.labs = levels(df$stage),
                 title = "Kaplan-Meier survival by clinical stage (R / survminer)",
                 ggtheme = theme_minimal())
save_surv_plot(g1, "r_km_by_stage.png")

# ---- 3. Kaplan-Meier by treatment arm ----------------------------------------
cat("\n=== Kaplan-Meier by treatment arm ===\n")
fit_arm <- survfit(Surv(time_months, event) ~ treatment_arm, data = df)
print(fit_arm)
lr_arm <- survdiff(Surv(time_months, event) ~ treatment_arm, data = df)
print(lr_arm)
p_arm <- 1 - pchisq(lr_arm$chisq, df = length(lr_arm$n) - 1)
cat(sprintf("Log-rank p-value (treatment arm): %.4g\n", p_arm))

g2 <- ggsurvplot(fit_arm, data = df, pval = TRUE, conf.int = TRUE,
                 risk.table = TRUE, risk.table.height = 0.25,
                 xlab = "Time (months)", ylab = "Overall survival probability",
                 legend.title = "Arm", legend.labs = levels(df$treatment_arm),
                 title = "Kaplan-Meier survival by treatment arm (R / survminer)",
                 ggtheme = theme_minimal())
save_surv_plot(g2, "r_km_by_arm.png")

# ---- 4. Multivariable Cox proportional hazards -------------------------------
cat("\n=== Multivariable Cox proportional hazards model ===\n")
cox <- coxph(Surv(time_months, event) ~ age + tumor_size_cm + positive_nodes +
               er_positive + her2_positive + stage + treatment_arm,
             data = df, ties = "efron")
print(summary(cox))

ci <- summary(cox)$conf.int
hr_table <- data.frame(
  term     = rownames(ci),
  HR       = ci[, "exp(coef)"],
  HR_lower = ci[, "lower .95"],
  HR_upper = ci[, "upper .95"],
  p_value  = summary(cox)$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)
print(hr_table, digits = 3)
write.csv(hr_table, file.path(outdir, "r_cox_hazard_ratios.csv"), row.names = FALSE)

# ---- 5. Proportional-hazards assumption check --------------------------------
cat("\n=== Schoenfeld residual test (proportional hazards assumption) ===\n")
print(cox.zph(cox))

# ---- 6. Forest plot ------------------------------------------------------------
g3 <- ggforest(cox, data = df, main = "Hazard ratios (95% CI), multivariable Cox model")
png(file.path(outdir, "r_cox_forest.png"), width = 9, height = 6, units = "in", res = 150)
print(g3)
dev.off()

cat("\nDone. Saved r_km_by_stage.png, r_km_by_arm.png, r_cox_forest.png, r_cox_hazard_ratios.csv in ",
    outdir, "\n", sep = "")
