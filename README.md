# HNSCC Survival Disparities in the Brazilian Public Health System (SUS)

> **Population-based survival analysis of head and neck squamous cell carcinoma**  
> IntegradorRHC/INCA · 2010–2023 · N ≈ 147,325 analytic cases

---

## Overview

This repository contains the complete analysis pipeline for a nationwide
population-based study of survival disparities in head and neck squamous cell
carcinoma (HNSCC) within Brazil's public health system (SUS). The study uses
hospital-based cancer registry data from the IntegradorRHC/INCA and targets
publication in *The Lancet Regional Health – Americas*.

The central analytic argument is framed around **structural disparities in
treatment access and care-process metrics** across Brazilian regions — not raw
regional survival differences, which are confounded by inter-state referral
bias (the "Southeast paradox").

---

## Repository Structure

```
.
├── R/
│   ├── 00_config.R              # palettes, themes, analysis helpers (km_plot with PH + RMST)
│   ├── 01_data_ingestion.R      # load IntegradorRHC .dbf files, filter HNSCC SCC
│   ├── 02_feature_engineering.R # variable construction, site classification (C01 = Oropharynx)
│   ├── 03_descriptive.R         # Table 1, referral bubble matrix
│   ├── 04_survival_main.R       # global KM curves + multivariable Cox
│   ├── 05_site_stratified.R     # site-stratified KM analyses
│   ├── 06_maps_and_disparities.R# choropleth maps, RT access, Moran's I
│   ├── 07_regional_deep_dive.R  # state-level decomposition
│   ├── 08_advanced_analyses.R   # PSM, XGBoost+SHAP, K-means, referral network
│   └── 09_sensitivity.R         # landmark, age-stratified, referral scatter
├── run_pipeline.R               # master orchestration script
├── README.md
└── output/                      # created at runtime (not tracked by git)
    ├── data/
    ├── figures/
    └── tables/
```

---

## Data

Data are obtained from the **IntegradorRHC** (Integrador dos Registros
Hospitalares de Câncer), coordinated by INCA/DATASUS and available at
[https://irhc.inca.gov.br/RHCNet/](https://irhc.inca.gov.br/RHCNet/).

Files expected: `rhc10.dbf` through `rhc23.dbf` (one per diagnosis year,
2010–2023). Set the path in `R/01_data_ingestion.R`.

**Data are not included in this repository.** The raw files are publicly
available from INCA/DATASUS; access is free and does not require ethics
approval (publicly available, de-identified secondary data).

---

## Installation

```r
# Install all required packages
install.packages(c(
  "tidyverse", "lubridate", "janitor", "foreign",
  "survival", "survminer", "gtsummary",
  "ggplot2", "patchwork", "ggtext", "ggrepel",
  "scales", "viridis", "broom",
  "geobr", "sf", "spdep",
  "xgboost", "pROC", "MatchIt",
  "networkD3", "igraph"
))
```

Requires R ≥ 4.2.0.

---

## Running the Pipeline

```bash
# Full pipeline
Rscript run_pipeline.R

# Resume from a specific step (e.g., after fixing data)
Rscript run_pipeline.R --from 4
```

Or interactively:

```r
source("run_pipeline.R")
```

---

## Key Methodological Decisions

### Site Classification (ICD-O/3)

**C01 (base of tongue) is classified as Oropharynx**, consistent with ICD-O/3
topography and with Nascimento de Carvalho et al. (Lancet Reg Health Am,
2025). Earlier versions of this code incorrectly included C01 in the Oral
Cavity block (C00–C06). This affected ~22,863 cases. A validation assertion
in `02_feature_engineering.R` confirms the correction at runtime.

| Site | ICD-O/3 codes |
|---|---|
| Oral Cavity | C00, C02–C06 |
| Oropharynx | **C01**, C09, C10 |
| Larynx | C32 |
| Hypopharynx | C12, C13 |
| Nasopharynx | C11 |

### Kaplan–Meier P-values and Non-Proportional Hazards

With N ≈ 147,000, the standard log-rank p-value is always < 0.001 and
conveys limited clinical information. Every KM figure therefore reports:

1. **Schoenfeld residuals test** (`cox.zph`) — GLOBAL p-value indicates
   whether the hazard ratio is constant over time. A significant result
   (p < 0.05) means curves cross because the hazard ratio changes, and the
   log-rank p-value should be interpreted with caution.

2. **Restricted Mean Survival Time (RMST)** at 3 years — the area under the
   KM curve up to τ = 3 years, interpretable as "expected life-years within
   3 years of diagnosis." RMST does not assume proportional hazards and is
   the primary effect-size measure for KM figures with documented PH
   violation.

PH test results for all figures are exported to `output/tables/ph_test_results.csv`.

### Cox Model — Primary Specification

```
Surv(years_fu, event) ~
  sex + age_group + race_group + region +
  stage_group + site + treatment + ttx_cat +
  strata(cohort)
```

- **Tobacco and alcohol excluded** from the primary model: São Paulo hospitals
  report 100% missingness for these variables (~40,700 cases), making this a
  structural data gap rather than random missing data. A sensitivity model
  including these variables is provided (Supplementary Table S1), but
  analyzes a different sub-population (non-SP hospitals) and is not
  directly comparable to the primary model.

- **`strata(cohort)`**: baseline hazard is allowed to vary by four diagnosis
  cohorts (2010–12, 2013–15, 2016–19, 2020–23) without constraining the PH
  assumption to hold across periods.

- **Race/skin color**: the Black/Brown protective HR (~0.92) is likely
  driven by differential missingness from SP hospitals and should not be
  interpreted causally.

### Outcome

**All-cause mortality** (not cancer-specific). Competing risks are addressed
via two sensitivity analyses (script 09): a 6-month landmark analysis and
age-stratified Cox models (<65 / ≥65 years).

### Referral Bias (the "Southeast Paradox")

The apparently worse unadjusted survival in the Southeast region reflects
referential bias: SP and RJ hospitals receive the most complex cases from
across Brazil. The referral network analysis (script 08) quantifies this —
São Paulo shows extreme betweenness centrality (29 vs < 3 for all other
states) and in-strength ≈ 1,466. The sensitivity scatter plot (script 09,
panel C) demonstrates a negative correlation between inter-state referral
volume and 3-year survival at the state level.

---

## Primary Outputs

| File | Description |
|---|---|
| `output/tables/table2_cox_primary.html` | Primary Cox HR table |
| `output/tables/ph_test_results.csv` | Schoenfeld PH tests for all KM figures |
| `output/tables/*_rmst.csv` | RMST at 3 years per KM figure |
| `output/tables/*_surv_stats.csv` | 1-, 3-, 5-year survival rates per KM |
| `output/tables/missingness_audit.csv` | Variable-level missingness |
| `output/tables/moran_i_results.csv` | Spatial autocorrelation (Moran's I) |
| `output/tables/network_metrics.csv` | Referral network centrality metrics |
| `output/data/cox_models.rds` | Fitted Cox models (used by script 09) |
| `output/session_info.txt` | R session information for reproducibility |

---

## Key Findings

- **78% advanced-stage presentation** (III/IV) — consistent with Nascimento
  de Carvalho et al. (2025) reporting 78.2% in 2000–2017.
- **No temporal improvement in survival** over 13 years (2010–2023).
- **Southeast paradox**: lower unadjusted survival in Brazil's most resourced
  region, explained by referential bias (advanced case-mix concentration).
- **Laryngeal carcinoma**: radiotherapy shows comparable or superior outcomes
  to surgery in registry-based analysis.
- **Spatial autocorrelation**: Moran's I = 0.301 (p = 0.009) for advanced-stage
  clustering — geographic concentration of late diagnosis is non-random.
- **São Paulo referral dominance**: betweenness centrality ≈ 29 (vs < 3 all
  other states); in-strength ≈ 1,466.

---

## Reference Literature

- Nascimento de Carvalho F, et al. Disparities in stage at diagnosis of head
  and neck tumours in Brazil: a comprehensive analysis of hospital-based
  cancer registries. *Lancet Reg Health Am.* 2025;42:100986.

- De Abreu M, et al. Head and neck cancer mortality by gender, region and
  ethnicity: a population-based study in Brazil. *Lancet Reg Health Am.*
  2026;53:101306.

---

## Ethics

This study uses publicly available, de-identified secondary data from the
IntegradorRHC/INCA. Ethics committee approval is not required (secondary
analysis of public registry data).

---

## License

Code: MIT License. Data: subject to INCA/DATASUS terms of use.

---

## Citation

> [Author names]. HNSCC survival disparities in the Brazilian public health
> system: a population-based analysis of 147,325 cases from IntegradorRHC,
> 2010–2023. [Journal, year, DOI — to be added upon acceptance].
