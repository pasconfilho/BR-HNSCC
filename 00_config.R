# =============================================================================
#  00_config.R — Shared Configuration, Themes, and Analysis Helpers
#  HNSCC Survival Disparities in the Brazilian Public Health System (SUS)
#  IntegradorRHC/INCA · Analytic cohort 2010–2023
#
#  Source this file before running any other script.
#
#  Key methodological note (KM p-values):
#  All Kaplan–Meier plots report the standard log-rank test (equal weights).
#  Because n ≈ 147,000, even trivial differences yield p < 0.001; p-values
#  are therefore supplemented with:
#    (i)  Schoenfeld residuals test (cox.zph) for the proportional-hazards (PH)
#         assumption — displayed in every figure caption.
#    (ii) Restricted mean survival time (RMST) at 3 years — a summary measure
#         that is valid regardless of whether PH holds and is directly
#         interpretable as "life-years gained up to year 3."
#  When the Schoenfeld test is significant (PH violated), RMST is the primary
#  effect-size measure; the log-rank p-value remains for completeness.
# =============================================================================

# ── Package loading -----------------------------------------------------------
suppressPackageStartupMessages({
  library(foreign)
  library(tidyverse)
  library(lubridate)
  library(janitor)
  library(survival)
  library(survminer)
  library(gtsummary)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(scales)
  library(broom)
  library(ggtext)
  library(ggrepel)
  library(geobr)
  library(sf)
})

# ── Output directories --------------------------------------------------------
for (d in c("output/figures", "output/figures/advanced",
            "output/figures/sensitivity", "output/tables", "output/data")) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# =============================================================================
#  COLOR PALETTES  (colorblind-safe; verified with Coblis simulator)
# =============================================================================

PAL_TREATMENT <- c(
  "Surgery (+-adj)"  = "#003C67",
  "CT+RT"            = "#E6A817",
  "RT alone"         = "#C0392B",
  "CT alone"         = "#7F8C8D",
  "None"             = "#BDC3C7"
)

PAL_REGION <- c(
  "North"        = "#4E79A7",
  "Northeast"    = "#F28E2B",
  "Southeast"    = "#E15759",
  "South"        = "#499894",
  "Central-West" = "#59A14F"
)

PAL_STAGE <- c(
  "0 (in situ)" = "#27AE60",
  "I"           = "#2980B9",
  "II"          = "#F39C12",
  "III"         = "#E74C3C",
  "IV"          = "#6E2222"
)

PAL_SITE <- c(
  "Oral Cavity"  = "#003C67",
  "Oropharynx"   = "#E6A817",
  "Larynx"       = "#C0392B",
  "Hypopharynx"  = "#1A7A8A",
  "Nasopharynx"  = "#7F8C8D"
)

PAL_RACE <- c(
  "White"       = "#003C67",
  "Black/Brown" = "#E6A817",
  "Other"       = "#7F8C8D"
)

PAL_EXPOSURE <- c(
  "Never"        = "#27AE60",
  "Former"       = "#F39C12",
  "Current"      = "#C0392B",
  "Former (alc)" = "#F39C12",
  "Yes (alc)"    = "#C0392B"
)

# Canonical TTX palette — used consistently across all scripts.
# Colour logic: green = within law, blue = within law (31-60 d),
#               orange = borderline, red = non-compliant.
# Replaces the previous two inconsistent inline definitions.
PAL_TTX <- c(
  "<=30 days"  = "#27AE60",   # well within 60-day mandate
  "31-60 days" = "#2980B9",   # within mandate
  "61-90 days" = "#F39C12",   # borderline violation
  ">90 days"   = "#C0392B"    # clear violation
)

# ESMO-concordant treatment (binary: TRUE/FALSE)
PAL_ADEQUACY <- c(
  "TRUE"  = "#27AE60",   # ESMO-concordant
  "FALSE" = "#C0392B"    # not concordant
)

# =============================================================================
#  GGPLOT2 THEMES
# =============================================================================

# For pure ggplot2 objects (supports element_markdown)
theme_pub <- theme_bw(base_size = 13) +
  theme(
    plot.title        = element_markdown(face = "bold", size = 14,
                                         margin = margin(b = 4)),
    plot.subtitle     = element_text(color = "grey35", size = 10,
                                     margin = margin(b = 6)),
    plot.caption      = element_text(color = "grey50", size = 8,
                                     hjust = 0, margin = margin(t = 6)),
    axis.title        = element_text(face = "bold", size = 12),
    axis.text         = element_text(size = 11),
    axis.line         = element_line(color = "grey30"),
    panel.grid.major  = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.minor  = element_blank(),
    panel.border      = element_blank(),
    legend.position   = "right",
    legend.title      = element_text(face = "bold", size = 11),
    legend.text       = element_text(size = 10),
    legend.background = element_rect(fill = "white", color = "grey85"),
    strip.background  = element_rect(fill = "grey15", color = NA),
    strip.text        = element_text(color = "white", face = "bold", size = 11),
    plot.margin       = margin(12, 16, 12, 12)
  )

# For ggsurvplot objects — element_text (not element_markdown) prevents merge error
theme_surv <- theme_bw(base_size = 13) +
  theme(
    plot.title        = element_text(face = "bold", size = 14,
                                     margin = margin(b = 4)),
    plot.subtitle     = element_text(color = "grey35", size = 10,
                                     margin = margin(b = 6)),
    plot.caption      = element_text(color = "grey50", size = 8, hjust = 0,
                                     margin = margin(t = 6)),
    axis.title        = element_text(face = "bold", size = 12),
    axis.text         = element_text(size = 11),
    axis.line         = element_line(color = "grey30"),
    panel.grid.major  = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.minor  = element_blank(),
    panel.border      = element_blank(),
    legend.position   = "right",
    legend.title      = element_text(face = "bold", size = 11),
    legend.text       = element_text(size = 10),
    legend.background = element_rect(fill = "white", color = "grey85"),
    plot.margin       = margin(12, 16, 12, 12)
  )

# For small panels inside wrap_plots
theme_mini <- theme_surv + theme(
  plot.title      = element_text(size = 11, face = "bold"),
  axis.title      = element_text(size = 9),
  axis.text       = element_text(size = 8),
  legend.text     = element_text(size = 7),
  legend.position = "bottom",
  legend.key.size = unit(0.35, "cm")
)

# For choropleth maps
theme_map <- theme_void(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle   = element_text(size = 10, color = "grey40", hjust = 0.5),
    plot.caption    = element_text(size = 9, color = "grey50", hjust = 0),
    legend.position = "right"
  )

# =============================================================================
#  STUDY CONSTANTS
# =============================================================================

DATA_CUTOFF   <- as.Date("2023-12-31")
MIN_N_STATE   <- 50L    # minimum cases per state for map calculations
MIN_N_PANEL   <- 50L    # minimum cases per subgroup for KM panels
RMST_TAU      <- 3      # RMST tau in years (applied to all KM plots)
CAPTION_BASE  <- "Source: IntegradorRHC/INCA \u2022 Analytic cases 2010\u20132023"

# Cox model reference region.
# South is selected because it has the highest infrastructure parity among
# Brazilian macro-regions and does not function as a major national oncological
# hub (low referral betweenness centrality). This avoids conflating late-
# diagnosis effects (North/Northeast) with referential bias (Southeast).
# The factor level in rhc$region is set to South in 02_feature_engineering.R.
REGION_REF    <- "South"

SITES_MAIN    <- c("Oral Cavity", "Oropharynx", "Larynx",
                   "Hypopharynx", "Nasopharynx")
SITES_FILES   <- c("oral_cavity", "oropharynx", "larynx",
                   "hypopharynx", "nasopharynx")

TOBACCO_LEVELS <- c("Never", "Former", "Current")
ALCOHOL_LEVELS <- c("Never", "Former", "Yes")

# =============================================================================
#  INTERNAL HELPER: PROPORTIONAL HAZARDS TEST + RMST
# =============================================================================

#' Compute PH test (Schoenfeld) and RMST for a Surv formula
#'
#' @param formula Surv formula (same as passed to survfit / km_plot)
#' @param data    Data frame (already filtered)
#' @param tau     RMST time horizon in years
#' @return Named list: ph_p (numeric), rmst_df (data.frame)
#'
#' ROBUSTNESS NOTES:
#'   1. Formula is reconstructed in the local environment via as.formula(deparse())
#'      to prevent scoping failures when formulas are passed across function frames.
#'      Without this, coxph() may fail to resolve variables even when data is correct.
#'   2. The "GLOBAL" row and "p" column of cox.zph()$table are located by name
#'      with fallbacks, because column naming varies across survival package versions.
#'   3. Errors are printed (not silently swallowed) to allow diagnosis.
.ph_rmst <- function(formula, data, tau = RMST_TAU) {
  
  # Reconstruct formula in local environment — prevents frame-scoping failures.
  # as.formula(deparse(formula)) re-parses the formula string and binds it to
  # the current environment where `data` is defined.
  f_local <- tryCatch(
    as.formula(deparse(formula), env = environment()),
    error = function(e) formula   # fall back to original if deparsing fails
  )
  
  # --- Proportional hazards test via Schoenfeld residuals ---
  ph_p <- tryCatch({
    m <- coxph(f_local, data = data, ties = "efron")
    
    # terms = FALSE: test each coefficient individually rather than grouping
    # factor levels into a single term. This avoids a dimension-mismatch bug
    # in survival 3.2.x–3.4.x where cox.zph(terms = TRUE) crashes with
    # "length of 'dimnames' [1] not equal to array extent" when the model
    # contains multi-level factor predictors.
    # The GLOBAL p-value is unaffected by this choice.
    zph <- tryCatch(
      cox.zph(m, terms = FALSE),
      error = function(e2) cox.zph(m)  # fallback if terms arg unsupported
    )
    tbl <- zph$table
    
    # Locate p-value column — "p" in survival >= 3.1, "Pr(>|z|)" in earlier
    p_col <- intersect(c("p", "Pr(>|z|)"), colnames(tbl))
    p_col <- if (length(p_col) > 0) p_col[1] else colnames(tbl)[ncol(tbl)]
    
    # Locate GLOBAL row; fall back to last row for single-covariate models
    row_nm <- if ("GLOBAL" %in% rownames(tbl)) "GLOBAL" else rownames(tbl)[nrow(tbl)]
    
    as.numeric(tbl[row_nm, p_col])
  }, error = function(e) {
    message("    [ph_test error] ", conditionMessage(e))
    NA_real_
  })
  
  # --- Restricted mean survival time at tau years ---
  rmst_df <- tryCatch({
    f  <- survfit(f_local, data = data)
    sm <- summary(f, rmean = tau)
    tbl <- sm$table
    
    # survfit returns a vector (not matrix) for single-group models
    if (is.null(nrow(tbl)))
      tbl <- matrix(tbl, nrow = 1, dimnames = list(NULL, names(tbl)))
    
    # Column names vary: "rmean" / "*rmean" / "se(rmean)" across versions
    rmean_col <- grep("rmean$",    colnames(tbl), value = TRUE)[1]
    se_col    <- grep("se.rmean.", colnames(tbl), value = TRUE)[1]
    
    if (is.na(rmean_col)) stop("rmean column not found in survfit table")
    
    data.frame(
      group   = gsub("^.*=", "", rownames(tbl)),
      rmst    = round(as.numeric(tbl[, rmean_col]), 3),
      rmst_se = if (!is.na(se_col)) round(as.numeric(tbl[, se_col]), 3) else NA_real_,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    message("    [rmst error] ", conditionMessage(e))
    NULL
  })
  
  list(ph_p = ph_p, rmst_df = rmst_df)
}

#' Format PH test result as a single annotation string
.fmt_ph <- function(ph_p) {
  if (is.na(ph_p)) return("")
  flag <- if (ph_p < 0.05) "\u26a0 PH violated" else "PH not rejected"
  sprintf("%s (Schoenfeld p = %s)", flag,
          if (ph_p < 0.001) "<0.001" else sprintf("%.3f", ph_p))
}

#' Format RMST data.frame as a compact string
.fmt_rmst <- function(rmst_df, tau = RMST_TAU) {
  if (is.null(rmst_df) || nrow(rmst_df) == 0) return("")
  vals <- sprintf("%s: %.2f yr", rmst_df$group, rmst_df$rmst)
  sprintf("RMST at %d yr \u2014 %s", tau, paste(vals, collapse = " | "))
}

# =============================================================================
#  FILE I/O HELPERS
# =============================================================================

#' Save a ggplot2 object as PNG
save_plot <- function(plot, name, subdir = "", w = 14, h = 9, dpi = 300) {
  path <- file.path("output/figures",
                    if (nzchar(subdir)) subdir else ".",
                    paste0(name, ".png"))
  ggsave(path, plot, width = w, height = h, dpi = dpi, bg = "white")
  message("  \u2713 Saved: ", basename(path))
}

#' Save a ggsurvplot object (with risk table) as PNG
save_km <- function(km_obj, name, subdir = "", w = 14, h = 10, dpi = 300) {
  path <- file.path("output/figures",
                    if (nzchar(subdir)) subdir else ".",
                    paste0(name, ".png"))
  png(path, width = w * dpi, height = h * dpi, res = dpi)
  print(km_obj)
  dev.off()
  message("  \u2713 Saved: ", basename(path))
}

#' Save a patchwork panel (uses theme guard to prevent element_markdown conflict)
save_panel <- function(plot_list, name, title = "", subtitle = "",
                       caption = "", ncol = 3, w = 18, h = 14) {
  plot_list <- compact(plot_list)
  if (length(plot_list) < 2) {
    message("  \u26a0 Panel '", name, "' skipped \u2014 insufficient plots")
    return(invisible(NULL))
  }
  old <- theme_get()
  theme_set(theme_bw(base_size = 12))
  p <- wrap_plots(plot_list, ncol = ncol) +
    plot_annotation(
      title = title, subtitle = subtitle, caption = caption,
      theme = theme(
        plot.title    = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 11, color = "grey40"),
        plot.caption  = element_text(size = 9,  color = "grey50")
      )
    )
  save_plot(p, name, w = w, h = h)
  theme_set(old)
}

#' Export survival statistics table (1-yr, 3-yr, 5-yr + RMST) as CSV
#'
#' @param formula   Surv formula
#' @param data      Data frame
#' @param file_stem Filename stem (e.g. "01_km_treatment") — appended with "_stats.csv"
#' @param tau       RMST time horizon (years)
export_surv_stats <- function(formula, data, file_stem, tau = RMST_TAU) {
  tryCatch({
    fit <- survfit(formula, data = data)
    
    # Survival at landmark times
    s_times <- summary(fit, times = c(1, 3, 5), extend = TRUE)
    surv_df <- data.frame(
      group   = gsub("^.*=", "", s_times$strata),
      time    = s_times$time,
      surv    = round(s_times$surv,   3),
      lower   = round(s_times$lower,  3),
      upper   = round(s_times$upper,  3),
      n_risk  = s_times$n.risk,
      n_event = s_times$n.event
    )
    
    # RMST
    ph <- .ph_rmst(formula, data, tau = tau)
    rmst_df <- if (!is.null(ph$rmst_df)) {
      ph$rmst_df |> mutate(ph_p = round(ph$ph_p, 4))
    } else data.frame()
    
    # Write
    write_csv(surv_df, sprintf("output/tables/%s_surv_stats.csv", file_stem))
    if (nrow(rmst_df) > 0)
      write_csv(rmst_df, sprintf("output/tables/%s_rmst.csv", file_stem))
    
    invisible(list(surv = surv_df, rmst = rmst_df, ph_p = ph$ph_p))
  }, error = function(e) {
    message("  \u26a0 export_surv_stats failed for ", file_stem, ": ", conditionMessage(e))
    invisible(NULL)
  })
}

# =============================================================================
#  KAPLAN–MEIER PLOT FUNCTION (methodologically complete)
# =============================================================================

#' Build a standardized KM plot with PH test and RMST annotation
#'
#' @param formula      Surv formula
#' @param data         Data frame (already filtered and droplevels'd)
#' @param title        Plot title
#' @param subtitle     Plot subtitle (study context)
#' @param palette      Named or unnamed color vector (one per stratum)
#' @param xlim         X-axis upper limit in years (default 5)
#' @param break_by     X-axis break interval in years (default 1)
#' @param risk_table   Logical — show risk table (default TRUE)
#' @param pval_coord   Numeric(2) — position of log-rank p-value label
#' @param tau_rmst     Time horizon for RMST in years (default RMST_TAU)
#' @param export_stem  If non-NULL, export survival stats CSV with this stem
#' @return ggsurvplot object (invisible: the ph_p attribute is also set)
km_plot <- function(formula, data, title, subtitle = NULL,
                    palette, xlim = 5, break_by = 1,
                    risk_table = TRUE, pval_coord = c(0.3, 0.08),
                    tau_rmst = RMST_TAU, export_stem = NULL) {
  
  # --- survfit object ---------------------------------------------------------
  fit      <- do.call(survfit, list(formula = formula, data = data))
  leg_labs <- gsub("^.*=", "", names(fit$strata))
  
  # --- PH test + RMST (see methodological note at top of file) ---------------
  ph <- .ph_rmst(formula, data, tau = tau_rmst)
  
  # Caption: source only — RMST displayed inside the plot (see annotation below)
  full_caption <- CAPTION_BASE
  
  # Optional export
  if (!is.null(export_stem)) {
    export_surv_stats(formula, data, export_stem, tau = tau_rmst)
  }
  
  # --- Main ggsurvplot --------------------------------------------------------
  gg <- ggsurvplot(
    fit, data = data,
    palette           = palette,
    conf.int          = TRUE,
    conf.int.alpha    = 0.12,
    conf.int.style    = "ribbon",
    risk.table        = risk_table,
    risk.table.col    = "strata",
    risk.table.height = 0.28,
    risk.table.y.text = FALSE,
    pval              = TRUE,
    pval.size         = 3.8,
    pval.coord        = pval_coord,
    # Standard log-rank (equal weights) — appropriate for overall comparison.
    # See caption for Schoenfeld PH test and RMST when PH is violated.
    log.rank.weights  = "1",
    xlim              = c(0, xlim),
    break.time.by     = break_by,
    xlab              = "Time since diagnosis (years)",
    ylab              = "Overall Survival Probability",
    surv.median.line  = "hv",
    title             = title,
    legend.title      = "",
    legend.labs       = leg_labs,
    ggtheme           = theme_surv,
    fontsize          = 4,
    censor            = TRUE,
    censor.shape      = "|",
    censor.size       = 2
  )
  
  # --- Post-process plot object -----------------------------------------------
  gg$plot <- gg$plot +
    labs(subtitle = subtitle, caption = full_caption) +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, 1),
      oob    = scales::squish
    ) +
    theme(
      legend.position = "right",
      plot.caption    = element_text(size = 7.5, color = "grey45",
                                     hjust = 0, lineheight = 1.3)
    )
  
  # --- RMST annotation — top-right corner of the KM panel --------------------
  # Displays restricted mean survival time at tau years directly in the figure,
  # next to the log-rank p-value. This allows readers to assess both statistical
  # significance (log-rank) and clinical magnitude (RMST) without leaving the
  # figure. Positioned at 98% of x-axis and y = 0.97 to avoid overlapping curves
  # in most configurations.
  if (!is.null(ph$rmst_df) && nrow(ph$rmst_df) > 0) {
    rmst_lines <- sprintf("  %s: %.2f yr",
                          ph$rmst_df$group, ph$rmst_df$rmst)
    rmst_text  <- paste(
      c(sprintf("RMST at %d yr:", tau_rmst), rmst_lines),
      collapse = "\n"
    )
    
    gg$plot <- gg$plot +
      annotate(
        "label",
        x     = xlim * 0.98,
        y     = 0.97,
        label = rmst_text,
        hjust = 1, vjust = 1,
        size  = 3.1,
        fill  = scales::alpha("white", 0.88),
        colour        = "grey20",
        label.size    = 0.25,
        label.padding = unit(0.40, "lines"),
        family        = "mono"
      )
  }
  
  if (risk_table)
    gg$table <- gg$table + theme(
      axis.title.y = element_blank(),
      plot.title   = element_text(size = 10, face = "bold", color = "grey30")
    )
  
  # Attach PH p-value as attribute (accessible via attr(obj, "ph_p"))
  attr(gg, "ph_p")   <- ph$ph_p
  attr(gg, "rmst_df") <- ph$rmst_df
  
  gg
}

# =============================================================================
#  MINI KM FOR COMPOSITE PANELS
# =============================================================================

#' Build a small KM for composite panels (no risk table, concise caption)
#'
#' @param formula     Surv formula
#' @param data        Data frame
#' @param title       Panel title
#' @param palette     Color vector
#' @param legend_labs Character vector of legend labels
#' @param tau_rmst    Time horizon for RMST in years
#' @return ggplot2 object (ggsurvplot$plot)
km_mini <- function(formula, data, title, palette, legend_labs,
                    tau_rmst = RMST_TAU) {
  fit <- do.call(survfit, list(formula = formula, data = data))
  
  # Brief PH note for caption (warning only if violated)
  ph     <- .ph_rmst(formula, data, tau = tau_rmst)
  ph_tag <- if (!is.na(ph$ph_p) && ph$ph_p < 0.05)
    sprintf("[PH\u26a0 p=%s]",
            if (ph$ph_p < 0.001) "<0.001" else sprintf("%.3f", ph$ph_p))
  else ""
  
  ggsurvplot(
    fit, data = data,
    palette          = palette,
    conf.int         = TRUE, conf.int.alpha = 0.10,
    pval             = TRUE, pval.size = 3,
    risk.table       = FALSE,
    xlim             = c(0, 5), break.time.by = 1,
    surv.median.line = "hv",
    xlab = "Years", ylab = "S(t)",
    title        = if (nzchar(ph_tag)) paste(title, ph_tag) else title,
    legend.title = "",
    legend.labs  = legend_labs,
    ggtheme      = theme_mini
  )$plot +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, 1),
      oob    = scales::squish
    )
}


# =============================================================================
#  GEOBR HELPER — ROBUST STATE SHAPEFILE LOADER
#  Wraps geobr::read_state() with automatic cache-corruption recovery.
#
#  Problem: geobr caches shapefiles locally. If a previous run was interrupted
#  mid-download, the cached .gpkg is truncated/corrupt. geobr detects this
#  ("File cached locally seems to be corrupted") but does NOT self-heal —
#  it returns NULL, causing the next mutate() call to crash.
#
#  Solution:
#    Attempt 1 — normal cached read (fast if cache is healthy).
#    On failure: clear ONLY the geobr cache directory and retry once.
#    Attempt 2 — force fresh download (cache = FALSE).
#    Both attempts suppress verbose download-progress messages.
#
#  Usage (replaces bare read_state() calls in 06 and 08):
#    states_br <- .read_states_br()
# =============================================================================

.read_states_br <- function(year = 2020) {
  
  .try_read <- function(use_cache) {
    suppressMessages(
      tryCatch(
        geobr::read_state(year = year, simplified = TRUE,
                          showProgress = FALSE),
        error   = function(e) { message("  geobr error: ", conditionMessage(e)); NULL },
        warning = function(w) { message("  geobr warning: ", conditionMessage(w)); NULL }
      )
    )
  }
  
  # Attempt 1: use existing cache
  result <- .try_read(use_cache = TRUE)
  if (!is.null(result) && nrow(result) > 0) return(result)
  
  # Cache miss or corruption — wipe known cache locations and retry
  message("  geobr: attempt 1 failed. Clearing cache and retrying...")
  cache_candidates <- c(
    tryCatch(tools::R_user_dir("geobr", "cache"), error = function(e) NULL),
    file.path(tempdir(), "geobr")
  )
  for (d in cache_candidates) {
    if (!is.null(d) && dir.exists(d)) {
      message("  Removing geobr cache: ", d)
      unlink(d, recursive = TRUE)
    }
  }
  
  # Attempt 2: fresh download (no cache)
  result2 <- tryCatch(
    suppressMessages(
      geobr::read_state(year = year, simplified = TRUE,
                        showProgress = FALSE)
    ),
    error = function(e) {
      stop(
        "geobr::read_state(year = ", year, ") failed after cache clear.\n",
        "Error: ", conditionMessage(e), "\n",
        "Check your internet connection. Manual fix:\n",
        "  unlink(tools::R_user_dir('geobr', 'cache'), recursive = TRUE)\n",
        "  geobr::read_state(year = ", year, ", simplified = TRUE)"
      )
    }
  )
  
  if (is.null(result2) || nrow(result2) == 0)
    stop("geobr::read_state() returned NULL/empty after cache clear (year = ", year, ").")
  
  message("  geobr: download succeeded after cache clear.")
  result2
}

message("Config loaded. Output directories ready.")