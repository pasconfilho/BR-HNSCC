# =============================================================================
#  run_pipeline.R — Master Pipeline Orchestration
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
#
#  Usage:
#    Rscript run_pipeline.R              # full pipeline
#    Rscript run_pipeline.R --from 4    # resume from script 04
#    source("run_pipeline.R")            # interactive R session
#
#  Prerequisites:
#    1. Edit DATA_DIR in files/01_data_ingestion.R or set HNSCC_DATA_DIR
#    2. Install packages: see README.md § Installation
#    3. R >= 4.2.0
# =============================================================================

start_time <- Sys.time()
cat(rep("=", 65), "\n", sep = "")
cat("  HNSCC/SUS Regional Disparities \u2014 Analysis Pipeline\n")
cat("  Started:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat(rep("=", 65), "\n\n", sep = "")

# ── Parse --from argument (Rscript only) ─────────────────────────────────────
args      <- commandArgs(trailingOnly = TRUE)
from_step <- 0L
if (length(args) > 0 && grepl("^--from", args[1])) {
  from_step <- as.integer(gsub("[^0-9]", "", args[1]))
  cat("Resuming from step:", from_step, "\n\n")
}

# ── Helper: source a script if step >= from_step ─────────────────────────────
run_step <- function(step, path, description) {
  if (step < from_step) {
    cat(sprintf("  [SKIP] %02d. %s\n", step, description))
    return(invisible(NULL))
  }
  if (!file.exists(path))
    stop(sprintf("Script not found: %s", path))
  cat(sprintf("\n%s\n  STEP %02d: %s\n%s\n",
              strrep("-", 65), step, description, strrep("-", 65)))
  t0 <- proc.time()
  source(path, local = FALSE)
  elapsed <- round((proc.time() - t0)["elapsed"], 1)
  cat(sprintf("\n  [DONE] Step %02d completed in %.1f sec\n", step, elapsed))
}

# =============================================================================
#  PIPELINE STEPS
# =============================================================================

# Step 00: Configuration — always sourced regardless of --from
source("files/00_config.R")

# Step 01: Load and filter IntegradorRHC .dbf files
run_step(1, "files/01_data_ingestion.R",
         "Data Ingestion (load IntegradorRHC .dbf files)")

# Step 02: Variable construction, site classification, cohort definition
#          CRITICAL: C01 (base of tongue) correctly classified as Oropharynx.
run_step(2, "files/02_feature_engineering.R",
         "Feature Engineering (variable construction, site classification)")

# Step 03: Descriptive analyses — Table 1, referral bubble matrix
run_step(3, "files/03_descriptive.R",
         "Descriptive Analyses (Table 1, referral matrix)")

# Step 04: Global KM curves + multivariable Cox model
#          Exports: cox_models.rds, ph_test_results.csv, *_rmst.csv
run_step(4, "files/04_survival_main.R",
         "Survival Analyses — Global KM + Cox (PH test + RMST)")

# Step 05: Site-stratified KM analyses (treatment × site, region × site, etc.)
run_step(5, "files/05_site_stratified.R",
         "Site-Stratified Analyses (KM per site × treatment/region/stage/exposure)")

# Step 06: Choropleth maps, regional treatment access metrics, Moran's I
run_step(6, "files/06_maps_and_disparities.R",
         "Maps and Disparities (choropleth, RT access, spatial autocorrelation)")

# Step 07: Regional deep-dive analyses
run_step(7, "files/07_regional_deep_dive.R",
         "Regional Deep-Dive (state-level decomposition)")

# Step 08: Referral network SNA + regional decomposition (Sequential Cox, Moran's I)
#          ML analyses (XGBoost, SHAP, K-means) and PSM removed from main paper scope.
#          Produces: network_metrics.csv (required by step 09)
run_step(8, "files/08_advanced_analyses.R",
         "Referral Network Analysis (SNA, Sequential Cox decomposition, Moran's I)")

# Step 09: Sensitivity and robustness analyses
#          Requires: cox_models.rds (step 04), network_metrics.csv (step 08),
#                    state_metrics.csv (step 06)
#          Includes: landmark, age-stratified, referral scatter, Lei dos 60 dias
run_step(9, "files/09_sensitivity.R",
         "Sensitivity Analyses (landmark, age-stratified, referral scatter, Lei 60 dias)")

# =============================================================================
#  COMPLETION REPORT
# =============================================================================

end_time <- Sys.time()
elapsed  <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 1)

cat("\n", rep("=", 65), "\n", sep = "")
cat("  PIPELINE COMPLETE\n")
cat("  Total time:", elapsed, "minutes\n")
cat("  Finished:", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n\n")

cat("  OUTPUT SUMMARY:\n")
cat("  output/data/\n")
cat("    rhc_hnscc_analytic.rds   -- analytic dataset (includes tx_adequate)\n")
cat("    cox_models.rds           -- primary (Gamma-Frailty), fixed-effects, sensitivity Cox\n")
cat("  output/tables/\n")
cat("    table2_cox_primary.html  -- Table 2: Fixed-effects Cox HR table\n")
cat("    s2_frailty_heterogeneity.html -- Supplementary: Gamma-Frailty Cox heterogeneity\n")
cat("    s0_cox_fixed_effects.html -- Supp. S0: Fixed-effects Cox (PH diagnostics)\n")
cat("    s1_cox_sensitivity.html  -- Supp. S1: Cox with tobacco + alcohol\n")
cat("    frailty_by_uf_hospital.csv -- Per-UF frailty estimates (theta)\n")
cat("    ph_test_results.csv      -- Schoenfeld PH tests (all KMs, via cox_fixed)\n")
cat("    *_rmst.csv               -- RMST at 3 years (per KM)\n")
cat("    *_surv_stats.csv         -- 1/3/5-yr survival rates (per KM)\n")
cat("    missingness_audit.csv    -- variable-level missingness (incl. tx_adequate)\n")
cat("    tx_adequacy_by_region_stage_site.csv -- ESMO concordance by region\n")
cat("    state_metrics.csv        -- state-level indicators\n")
cat("    network_metrics.csv      -- referral network centralities (betweenness, in-strength)\n")
cat("    sensitivity_E_lei60_regional_compliance.csv -- Lei 12.732 compliance by region\n")
cat("  output/figures/\n")
cat("    0*_*.png                 -- main figures\n")
cat("    s*_*.png                 -- supplementary figures\n")
cat("    sensitivity/sens_*.png   -- sensitivity figures (A,B,C,E,F)\n")
cat("    advanced/adv_*.png       -- network/decomposition figures (A,B,E,G,H)\n")
cat(rep("=", 65), "\n", sep = "")

# Export session information for reproducibility
session_path <- "output/session_info.txt"
sink(session_path)
cat("Session information\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
print(sessionInfo())
sink()
message("Session info saved to: ", session_path)
