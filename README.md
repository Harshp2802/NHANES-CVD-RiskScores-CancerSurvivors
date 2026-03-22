# NHANES Cardiovascular Risk Score Performance in Cancer Survivors (2001–2018)

> **Performance of Traditional Cardiovascular Risk Scores in Cancer Survivors: Statistical Optimization vs. Clinical Utility**
> 
> *Harsh A. Patel, MBBS · Pranathi Tella, MBBS · Saifullah Syed, MD · Harshith Thyagaturu, MD MS FACC · Brijesh Patel, DO FACC*

---

## 📌 Overview

This repository contains the complete STATA analysis pipeline for a **nationally representative retrospective cohort study** evaluating three established cardiovascular (CV) risk prediction tools — **ASCVD**, **PREVENT**, and **Framingham Risk Score (FRS)** — for predicting **cardiovascular mortality** in U.S. cancer survivors, using NHANES 2001–2018 linked with National Death Index (NDI) mortality data.

The study uniquely evaluates whether **Youden Index optimization** of risk score cutpoints can improve discriminative performance beyond standard clinical thresholds (7.5%, 20%) in this high-risk population.

---

## 🔬 Research Question

> *Can traditional general-population cardiovascular risk scores — ASCVD, PREVENT, and Framingham — adequately predict CVD mortality in cancer survivors, and does statistical recalibration via Youden Index optimization offer meaningful clinical improvement?*

---

## 👥 Study Cohorts

| Cohort | N (Unweighted) | N (Weighted) | Risk Scores Applied |
|---|---|---|---|
| ASCVD / Framingham | 634 | 2,937,598 | ASCVD, Framingham |
| PREVENT | 429 | 2,113,856 | PREVENT (2023 AHA) |

**Starting population:** 91,351 NHANES participants (2001–2018)  
→ 19,368 after CVD exclusions (primary prevention framework)  
→ 3,919 after excluding missing key variables  
→ 634 / 429 cancer survivor sub-cohorts

---

## 📁 Repository Structure

```
NHANES-CVD-RiskScores-CancerSurvivors/
│
├── README.md
│
├── NHANES_CVD_Risk_Scores_Cancer_Survivors.do    ← Main analysis file
│
├── data/
│   └── (Not included — download from NHANES & NDI; see Data Sources below)
│
└── supplements/
    └── variable_mapping.md                        ← NHANES code → variable crosswalk
```

---

## 📊 Data Sources

| Source | Description | Access |
|---|---|---|
| **NHANES 2001–2018** | Demographics, labs, questionnaires, medications | [CDC NHANES](https://www.cdc.gov/nchs/nhanes/) |
| **NDI Mortality Linkage File** | Cause of death, follow-up to Dec 31, 2019 | [NCHS Data Linkage](https://www.cdc.gov/nchs/data-linkage/mortality.htm) |

> Raw data files are **not included** in this repository per NCHS data use terms. All data are publicly available.

---

## 🧬 Key Variable Definitions

### Outcome
```stata
* CVD mortality: ICD-10 cardiovascular + cerebrovascular death codes
gen cvd_death = inlist(ucod_leading, 1, 5)

* Survival time: months from NHANES exam to CVD death or Dec 31, 2019
stset permth_int, failure(event == 1)
```

### eGFR (CKD-EPI 2021 — required for PREVENT)
```stata
gen egfr21 = 142 * (min_scr^alpha) * (max_scr^-1.200) * (0.9938^age) * cond(female, 1.012, 1)
```

### Risk Score Cutpoints Evaluated

| Score | Standard | High-Risk | Youden-Optimized |
|---|---|---|---|
| ASCVD | 7.5% | 20% | 19.46% |
| PREVENT | 7.5% | 20% | 11.92% |
| Framingham | 10% | 20% | 30.25% |

---

## 📐 Statistical Methods

| Method | Purpose | Stata Command |
|---|---|---|
| **Youden Index** | Optimal discrimination cutpoint | `cutpt` (ssc) |
| **ROC / AUC** | Discrimination performance | `roccomp` |
| **DeLong non-parametric test** | AUC comparison across thresholds | `roccomp` (default) |
| **Somers' D / C-statistic** | Rank-based discrimination | `somersd` (ssc) |
| **Survey-weighted Poisson regression** | Risk ratio (RR) estimation | `svy: poisson, irr` |
| **Fine-Gray competing risks** | Non-CVD deaths as competing event | `stcrreg` |
| **Cox proportional hazards** | Time-to-event analysis | `stcox` |
| **LASSO logistic** | Exploratory variable selection | `lasso logit` |
| **Decision Curve Analysis** | Clinical net benefit | `dca` (ssc) |
| **Hosmer-Lemeshow GOF** | Calibration assessment | `estat gof` |

---

## 📋 NHANES Modules Used (All 9 Cycles: 2001–2018)

All modules were appended across **9 consecutive NHANES cycles** (2001-02 through 2017-18) before merging by participant ID (`seqn`).

| Section | Module | NHANES Code | Key Variables | Variable Notes |
|---|---|---|---|---|
| 1a | Demographics | DEMO | `age`, `gender`, `race`, `educyr`, `marriage`, `wtmec2yr`, `sdmvstra`, `sdmvpsu` | Consistent across all cycles |
| 1b | Blood Pressure | BPX | `bpxsy2`, `bpxsy3` → `sbp_avg` | Average of 2nd & 3rd readings per NHANES protocol |
| 1c | Body Measures | BMX | `bmxbmi` → `bmi` | Consistent across all cycles |
| 1d | Cholesterol (Total & HDL) | TCHOL / HDL | `lbxtc` → `chol`, `lbdhdd` → `hdl` | Fasting-only samples used |
| 1e | Biochemistry / Creatinine | BIOPRO | `lbxscr`/`lbdscr` → `creat` → `egfr21`, `lbxsalb` → `albumin` | ⚠️ Variable renamed: `lbxscr` (2001–06) → `lbdscr` (2007–18) — harmonized with `capture rename` |
| 1f | Medical Conditions | MCQ | `mcq220` → `cancer`, `mcq160b-g` → `hf`, `cad`, `mi`, `stroke`, `angina`, `emphysema` | Consistent across all cycles |
| 1g | Hypertension | BPQ | `bpq020` → `htn`, `bpq050a` → `trhtn` | Consistent across all cycles |
| 1h | Diabetes | DIQ | `diq010` → `diabetes`/`dm` | Consistent 2001–2018 |
| 1i | Smoking | SMQ | `smq020` → `smoker`, `smq040` → `smokenow` | Consistent across all cycles |
| 1j | Prescription Medications | RXQ | `rxddrug` → `statin_flag` | ⚠️ Variable renamed: `rxd240b` (2001–02) → `rxddrug` (2003–18); handled separately in Section 2 |
| 1k | NDI Mortality Linkage | NDI | `mortstat`, `ucod_leading`, `permth_int` | Single file covers all cycles; follow-up to Dec 31, 2019 |

### Survey Weight Formula
```stata
* Pooled weight for 9-cycle analysis (2001–2018)
gen wtmec_18yr = wtmec2yr / 9
svyset [pweight=wtmec_18yr], singleunit(certainty) strata(sdmvstra) psu(sdmvpsu)
```

---

## 📈 Key Results

| Score | Threshold | AUC (95% CI) |
|---|---|---|
| ASCVD | Standard (7.5%) | 0.56 (0.53–0.59) |
| ASCVD | Youden (19.46%) | **0.68** |
| PREVENT | Standard (7.5%) | 0.64 |
| PREVENT | Youden (11.92%) | **0.71** |
| Framingham | Standard (10%) | 0.53 (0.49–0.57) |
| Framingham | Youden (30.25%) | **0.68** |

> **Key finding:** Youden-optimization improved statistical discrimination but increased the low-risk group's CVD mortality rate from 2.8% → 4.1% (RR = 1.47), highlighting that statistical recalibration does not resolve the structural failure of these models to capture cardiotoxic exposures in cancer survivors.

---

## ⚙️ How to Run

### 1. Install required user-written Stata commands
```stata
ssc install cutpt       // Youden optimal cutpoint
ssc install somersd     // Somers' D / C-statistic
ssc install ascvd       // ACC/AHA Pooled Cohort Equations
ssc install prevent10   // AHA PREVENT score (2023)
ssc install framingham  // Framingham Risk Score
ssc install dca         // Decision curve analysis
ssc install diagtest    // Diagnostic test statistics
```

### 2. Download NHANES data — all 9 cycles
Visit [https://www.cdc.gov/nchs/nhanes/](https://www.cdc.gov/nchs/nhanes/) and download the following modules for **each of the 9 cycles**:

| Cycle | Years | NHANES URL path |
|---|---|---|
| 1 | 2001–02 | `/nhanes/nhanes2001-2002/` |
| 2 | 2003–04 | `/nhanes/nhanes2003-2004/` |
| 3 | 2005–06 | `/nhanes/nhanes2005-2006/` |
| 4 | 2007–08 | `/nhanes/nhanes2007-2008/` |
| 5 | 2009–10 | `/nhanes/nhanes2009-2010/` |
| 6 | 2011–12 | `/nhanes/nhanes2011-2012/` |
| 7 | 2013–14 | `/nhanes/nhanes2013-2014/` |
| 8 | 2015–16 | `/nhanes/nhanes2015-2016/` |
| 9 | 2017–18 | `/nhanes/nhanes2017-2018/` |

Modules needed per cycle: `DEMO`, `BPX`, `BMX`, `TCHOL`, `HDL`, `BIOPRO`, `MCQ`, `BPQ`, `DIQ`, `SMQ`, `RXQ`

Also download the **NDI Mortality Linkage file** (covers all cycles, one file):  
→ [NCHS Data Linkage](https://www.cdc.gov/nchs/data-linkage/mortality.htm) — `NHANES_2001_2018_MORT_2019_PUBLIC.dta`

### 3. Update file paths
Search for `/*** PATH ***/` in the `.do` file and replace with your local directory:
```stata
* Replace this:
use "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2001-02.dta"
* With your path, e.g.:
use "/Users/yourname/NHANES DATA/DEMO/DEMO 2001-02.dta"
```

### 4. Run sections sequentially
The `.do` file is organized into 21 clearly labeled sections:
- **Sections 1:** Append all 9 cycles for each module (DEMO, BPX, BMX, CHOL, BIOPRO, MCQ, BPQ, DIQ, SMQ, RXQ, NDI)
- **Sections 2–3:** Statin flag creation, variable harmonization & renaming
- **Sections 4–8:** Exclusion criteria, eGFR, risk score calculation (ASCVD, PREVENT, Framingham)
- **Sections 9–11:** Survey design setup, CVD mortality outcome, risk categories
- **Sections 12–20:** All statistical analyses (ROC, Somers' D, competing risks, DCA, LASSO)
- **Section 21:** Table 1 descriptives

---

## ⚠️ Notes

- **Comparison between scores should be interpreted cautiously** — ASCVD/FRS and PREVENT use distinct eligibility criteria and separate sub-cohorts
- All analyses are **survey-weighted** using NHANES MEC examination weights divided by 9 cycles (`wtmec2yr / 9`) for the 2001–2018 pooled period
- **Stata version 19.0** (StataCorp, College Station, TX) was used for all analyses
- **Variable name changes across cycles** — two variables require harmonization before analysis:
  - Creatinine: `lbxscr` (cycles 2001–06) → `lbdscr` (cycles 2007–18) — handled with `capture rename` in Section 1e
  - Statin medication: `rxd030`/`rxd240b` (cycle 2001–02) → `rxduse`/`rxddrug` (cycles 2003–18) — handled separately in Sections 2b and 2c
- **Fasting status**: Lipid values (total cholesterol, HDL) were restricted to participants who completed an 8–24 hour fast, per risk score validity requirements

---

## 👤 Author

**Harsh A. Patel, MBBS**  
Cardiovascular Outcomes Researcher  
Geetanjali Medical College and Hospital, Udaipur, India  
📧 Drharshpatel08@gmail.com  
🔗 [ORCID] | [Google Scholar] | [LinkedIn]

---

## 📜 Citation

```
Patel HA, Tella P, Syed S, Thyagaturu H, Patel B. Performance of Traditional 
Cardiovascular Risk Scores in Cancer Survivors: Statistical Optimization vs. 
Clinical Utility. [Journal, Year].
Analysis code: https://github.com/Harshp2802/Harsh-Patel
```

---

## 📄 License

Code shared for research reproducibility under the [MIT License](LICENSE).  
Data are publicly available from NCHS/CDC subject to their data use policies.
