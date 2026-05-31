# =============================================================================
#  05_site_stratified.R — Analyses Stratified by Anatomical Site
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
# =============================================================================
# Requires: 00_config.R, rhc in memory (from 02_feature_engineering.R)
# Outputs:  figures/10a-10g (up to 7 × 5 = 35 individual plots)
#           figures/11-12c (4 composite panels)
#
# FACTOR LEVEL NOTE:
#   The `region` factor has South as its first level (Cox reference category,
#   set in 02_feature_engineering.R). In KM plots this affects the legend
#   ordering (South appears first). The palette extraction uses PAL_REGION
#   by name so colors remain correct regardless of level ordering.
# =============================================================================

message("\n=== 05. SITE-STRATIFIED ANALYSES ===")

# Analysis variables and labels for stratified KM
strat_vars <- list(
  list(var = "treatment", label = "Treatment Modality",
       file = "trat",    palette = PAL_TREATMENT, filter_levels = names(PAL_TREATMENT)),
  list(var = "region",    label = "Region of Residence",
       file = "region",  palette = PAL_REGION,    filter_levels = NULL),
  list(var = "stage",     label = "Clinical Stage",
       file = "stage",   palette = PAL_STAGE,     filter_levels = names(PAL_STAGE)),
  list(var = "ttx_cat",   label = "Time to Treatment",
       file = "ttx",
       # Palette aligned with sens_E (09_sensitivity.R): green=fast, red=delayed
       palette = c("<=30 days"  = "#27AE60",
                   "31-60 days" = "#2980B9",
                   "61-90 days" = "#F39C12",
                   ">90 days"   = "#C0392B"),
       filter_levels = NULL),
  list(var = "tobacco",   label = "Tobacco History",
       file = "tobacco",
       palette = c(Never = "#27AE60", Former = "#F39C12", Current = "#C0392B"),
       filter_levels = NULL),
  list(var = "alcohol",   label = "Alcohol History",
       file = "alcohol",
       palette = c(Never = "#27AE60", Former = "#F39C12", Yes = "#C0392B"),
       filter_levels = NULL)
)

# ── LOOP: Individual KM plots for each site × stratification variable ---------
for (i in seq_along(SITES_MAIN)) {
  s       <- SITES_MAIN[i]
  s_file  <- SITES_FILES[i]
  d_site  <- rhc |> filter(site == s)

  cat("\n  ── Site:", s, "| n =", nrow(d_site),
      "| events =", sum(d_site$event), "\n")

  for (sv in strat_vars) {
    # Filter levels if specified (e.g., drop "Unknown" treatment)
    d <- if (!is.null(sv$filter_levels))
      d_site |> filter(.data[[sv$var]] %in% sv$filter_levels) |> droplevels()
    else
      d_site |> filter(!is.na(.data[[sv$var]])) |> droplevels()

    if (nrow(d) < MIN_N_PANEL || n_distinct(d[[sv$var]]) < 2) {
      message("    Skipping: ", sv$label, " (insufficient data)")
      next
    }

    # Get palette in correct level order
    lvls    <- levels(d[[sv$var]])
    palette <- unname(sv$palette[lvls[lvls %in% names(sv$palette)]])

    formula <- as.formula(paste0("Surv(years_fu, event) ~ ", sv$var))
    km_obj  <- km_plot(
      formula  = formula,
      data     = d,
      title    = paste0("Survival by ", sv$label, " \u2014 ", s),
      subtitle = "HNSCC/SUS 2010-2023",
      palette  = palette
    )
    fname <- paste0("10", letters[which(sapply(strat_vars, `[[`, "file") ==
                                         sv$file)], "_km_",
                    sv$file, "_", s_file)
    save_km(km_obj, fname)
  }

  # ── 10g. Composite panel: Exposure × Treatment within each site -------------
  # Layout: 2 rows × 3 cols
  # Row 1: Tobacco (Never / Former / Current) — curves = treatment modality
  # Row 2: Alcohol (Never / Former / Yes)     — curves = treatment modality

  make_site_exposure_panels <- function(data, exposure_var,
                                        exposure_levels, row_label) {
    map(exposure_levels, function(lvl) {
      d_sub <- data |>
        filter(.data[[exposure_var]] == lvl,
               treatment %in% names(PAL_TREATMENT)) |>
        droplevels()
      if (nrow(d_sub) < MIN_N_PANEL || n_distinct(d_sub$treatment) < 2)
        return(NULL)
      labs <- gsub("^.*=", "", names(
        survfit(Surv(years_fu, event) ~ treatment, data = d_sub)$strata
      ))
      km_mini(Surv(years_fu, event) ~ treatment, d_sub,
              paste0(row_label, ": ", lvl),
              unname(PAL_TREATMENT[levels(d_sub$treatment)]),
              labs)
    })
  }

  plots_expo <- c(
    make_site_exposure_panels(d_site, "tobacco", TOBACCO_LEVELS, "Tobacco"),
    make_site_exposure_panels(d_site, "alcohol", ALCOHOL_LEVELS, "Alcohol")
  )

  save_panel(
    plots_expo,
    paste0("10g_km_exposure_treatment_", s_file),
    title    = paste0("Survival by Treatment \u00d7 Exposure \u2014 ", s),
    subtitle = paste("Row 1: Tobacco | Row 2: Alcohol \u2022",
                     "HNSCC/SUS 2010-2023"),
    caption  = paste("Each panel = exposure level; curves = treatment modality",
                     "| p-value: log-rank |", CAPTION_BASE),
    ncol = 3, w = 18, h = 13
  )
}

# =============================================================================
#  COMPOSITE PANELS: All sites side-by-side
# =============================================================================

message("\n  Building composite panels (all sites)...")

# ── 11. Treatment × site composite -------------------------------------------
save_panel(
  map(SITES_MAIN, function(s) {
    d <- rhc |> filter(site == s, treatment %in% names(PAL_TREATMENT)) |>
      droplevels()
    if (n_distinct(d$treatment) < 2) return(NULL)
    labs <- gsub("^.*=", "", names(
      survfit(Surv(years_fu, event) ~ treatment, d)$strata))
    km_mini(Surv(years_fu, event) ~ treatment, d, s,
            unname(PAL_TREATMENT[levels(d$treatment)]), labs)
  }),
  "11_panel_treatment_by_site",
  title    = "Survival by Treatment \u2014 Stratified by Anatomical Site",
  subtitle = "HNSCC/SUS 2010-2023",
  caption  = paste(CAPTION_BASE, "| p-value: log-rank test"),
  ncol = 3, w = 18, h = 14
)

# ── 12. Region × site composite ----------------------------------------------
save_panel(
  map(SITES_MAIN, function(s) {
    d <- rhc |> filter(site == s, !is.na(region)) |> droplevels()
    if (n_distinct(d$region) < 2) return(NULL)
    labs <- gsub("^.*=", "", names(
      survfit(Surv(years_fu, event) ~ region, d)$strata))
    km_mini(Surv(years_fu, event) ~ region, d, s,
            unname(PAL_REGION[levels(d$region)]), labs)
  }),
  "12_panel_region_by_site",
  title    = "Survival by Region \u2014 Stratified by Anatomical Site",
  subtitle = "HNSCC/SUS 2010-2023",
  caption  = paste(CAPTION_BASE, "| p-value: log-rank test"),
  ncol = 3, w = 18, h = 14
)

# ── 12b. Tobacco × site composite --------------------------------------------
save_panel(
  map(SITES_MAIN, function(s) {
    d <- rhc |> filter(site == s, !is.na(tobacco)) |> droplevels()
    if (n_distinct(d$tobacco) < 2) return(NULL)
    labs <- gsub("^.*=", "", names(
      survfit(Surv(years_fu, event) ~ tobacco, d)$strata))
    km_mini(Surv(years_fu, event) ~ tobacco, d, s,
            c("#27AE60","#F39C12","#C0392B")[seq_along(labs)], labs)
  }),
  "12b_panel_tobacco_by_site",
  title    = "Survival by Tobacco History \u2014 Stratified by Anatomical Site",
  subtitle = "HNSCC/SUS 2010-2023 \u2022 Never / Former / Current",
  caption  = paste(CAPTION_BASE, "| p-value: log-rank test"),
  ncol = 3, w = 18, h = 14
)

# ── 12c. Alcohol × site composite --------------------------------------------
save_panel(
  map(SITES_MAIN, function(s) {
    d <- rhc |> filter(site == s, !is.na(alcohol)) |> droplevels()
    if (n_distinct(d$alcohol) < 2) return(NULL)
    labs <- gsub("^.*=", "", names(
      survfit(Surv(years_fu, event) ~ alcohol, d)$strata))
    km_mini(Surv(years_fu, event) ~ alcohol, d, s,
            c("#27AE60","#F39C12","#C0392B")[seq_along(labs)], labs)
  }),
  "12c_panel_alcohol_by_site",
  title    = "Survival by Alcohol History \u2014 Stratified by Anatomical Site",
  subtitle = "HNSCC/SUS 2010-2023 \u2022 Never / Former / Yes",
  caption  = paste(CAPTION_BASE, "| p-value: log-rank test"),
  ncol = 3, w = 18, h = 14
)

message("  Site-stratified analyses complete.")
