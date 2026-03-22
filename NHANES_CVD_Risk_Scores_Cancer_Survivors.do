/*============================================================================
  PROJECT:  Performance of Traditional Cardiovascular Risk Scores in 
            Cancer Survivors: Statistical Optimization vs. Clinical Utility

  AUTHOR:   Harsh A. Patel, MBBS
  DATA:     NHANES 2001–2018 (9 cycles) linked with National Death Index (NDI)
  DATE:     2025

  DESCRIPTION:
  This file builds a master analysis database of cancer survivors from 
  NHANES 2001–2018 and evaluates the discriminative performance of three 
  cardiovascular risk scores — ASCVD (Pooled Cohort Equations), PREVENT 
  (2023 AHA), and Framingham Risk Score — for predicting cardiovascular 
  mortality. Youden-optimized cutoffs are compared against standard 
  clinical thresholds (7.5%, 20%).

  COHORTS:
    - ASCVD / Framingham cohort : 634 cancer survivors (weighted N = 2,937,598)
    - PREVENT cohort             : 429 cancer survivors (weighted N = 2,113,856)

  OUTCOME: CVD mortality (ICD-10: I00–I09, I11, I13, I20–I51, I60–I69)
           Follow-up through December 31, 2019

  NOTE: Update all file paths (marked with *** PATH ***) before running.
  Raw NHANES data available at: https://www.cdc.gov/nchs/nhanes/
  Mortality linkage file:       https://www.cdc.gov/nchs/data-linkage/mortality.htm

  REQUIRED USER-WRITTEN STATA COMMANDS (install via ssc):
    ssc install cutpt        // Optimal cutpoint via Youden Index
    ssc install diagtest     // Diagnostic test statistics
    ssc install somersd      // Somers' D / C-statistic
    ssc install ascvd        // ACC/AHA Pooled Cohort Equations
    ssc install prevent10    // AHA PREVENT score (2023)
    ssc install framingham   // Framingham Risk Score (D'Agostino 2008)
    ssc install dca          // Decision curve analysis
============================================================================*/


/*============================================================================
  SECTION 1: APPEND NHANES MODULE FILES ACROSS ALL 9 CYCLES (2001–2018)
  
  9 consecutive NHANES cycles are used: 2001-02, 2003-04, 2005-06, 2007-08,
  2009-10, 2011-12, 2013-14, 2015-16, 2017-18.
  
  Each cycle releases separate module files. We append across ALL cycles
  to create one merged file per domain, then merge by SEQN (participant ID).

  IMPORTANT VARIABLE NAME CHANGES ACROSS CYCLES:
    - Statin (2001-02): rxd030 (use flag), rxd240b (drug name) 
    - Statin (2003-18): rxduse, rxddrug  
    - Diabetes (2001-16): diq010
    - BMI: bmxbmi (consistent across all cycles)
    - Creatinine: lbxscr (2001-06), lbdscr (2007-18) — harmonize after append

  NOTE ON SURVEY WEIGHTS:
    wtmec2yr is a 2-year cycle weight. For pooled analysis across 9 cycles,
    divide by 9: gen wtmec_18yr = wtmec2yr / 9
    This ensures nationally representative estimates for the full 2001–2018 period.
============================================================================*/


* --- 1a. Demographics (DEMO) — All 9 cycles ---
* Contains: age, sex, race, education, income, survey weights (wtmec2yr, sdmvstra, sdmvpsu)
use "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/DEMO/DEMO MERGED.dta", replace


* --- 1b. Blood Pressure Examination (BPX) — All 9 cycles ---
* Contains: bpxsy1-bpxsy4 (SBP readings), bpxdi1-bpxdi4 (DBP readings)
* Note: We use average of 2nd and 3rd readings (bpxsy2, bpxsy3) per NHANES protocol
use "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/BLOOD PRESSURE/BPX MERGED.dta", replace


* --- 1c. Body Measures (BMX) — All 9 cycles ---
* Contains: bmxbmi (BMI), bmxwt (weight), bmxht (height)
use "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/BODY MEASURES/BMX MERGED.dta", replace


* --- 1d. Cholesterol — Total & HDL (TCHOL / HDL) — All 9 cycles ---
* Contains: lbxtc (total cholesterol), lbdhdd/lbxhdd (HDL)
* Note: Fasting required — non-fasting lipids excluded per risk score validity criteria
use "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/CHOLESTEROL/CHOL MERGED.dta", replace


* --- 1e. Standard Biochemistry Profile (BIOPRO) — All 9 cycles ---
* Contains: lbxscr/lbdscr (serum creatinine for eGFR), lbxsbu (BUN), lbxsalb (albumin)
* Note: Variable name changed — lbxscr (2001-06) → lbdscr (2007-18). Harmonize below.
use "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO 2017-18.dta"

* Harmonize creatinine variable name across cycles
capture rename lbxscr creat     // 2001-06 variable name
capture rename lbdscr creat     // 2007-18 variable name
capture rename lbxsalb albumin  // albumin (used in LASSO)
save "/*** PATH ***/MORTALITY DATA NHANES/BIOCHEMISTRY/BIOPRO MERGED.dta", replace


* --- 1f. Medical Conditions Questionnaire (MCQ) — All 9 cycles ---
* Contains: mcq220 (cancer), mcq160b (HF), mcq160c (CAD), mcq160d (angina),
*           mcq160e (MI), mcq160f (stroke), mcq160g (emphysema)
use "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/MED CONDITION/MEDCD MERGED.dta", replace


* --- 1g. Hypertension Questionnaire (BPQ) — All 9 cycles ---
* Contains: bpq020 (ever told had high BP), bpq050a (currently on antihypertensive Rx)
use "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE - HTN/HTN MERGED.dta", replace


* --- 1h. Diabetes Questionnaire (DIQ) — All 9 cycles ---
* Contains: diq010 (ever told had diabetes)
use "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- DM/DM MERGED.dta", replace


* --- 1i. Smoking Questionnaire (SMQ) — All 9 cycles ---
* Contains: smq020 (ever smoked 100 cigarettes), smq040 (do you now smoke = smokenow)
use "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/QUESTIONAARE- SMOKING/SMOKING MERGED.dta", replace


* --- 1j. Prescription Medications (RXQ) — All 9 cycles ---
* Contains drug names used to derive statin flag
* IMPORTANT: Variable names differ between early and later cycles — handled in Section 2b/2c
*   2001-02: rxd030 (use flag), rxd240b (drug name)
*   2003-18: rxduse (use flag), rxddrug (drug name)
use "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2001-02.dta", clear
append using ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2003-04.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2005-06.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2007-08.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2009-10.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2011-12.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2013-14.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2015-16.dta" ///
    "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ 2017-18.dta"
save "/*** PATH ***/MORTALITY DATA NHANES/MEDICATIONS/RXQ MERGED.dta", replace


* --- 1k. NDI Mortality Linkage File ---
* Linked mortality file from National Death Index — one file covers all cycles
* Follow-up through December 31, 2019
* Contains: mortstat (vital status), ucod_leading (underlying cause of death),
*           permth_int (follow-up months from exam date)
* Download from: https://www.cdc.gov/nchs/data-linkage/mortality.htm
use "/*** PATH ***/MORTALITY DATA NHANES/MORTALITY/NHANES_2001_2018_MORT_2019_PUBLIC.dta", clear
save "/*** PATH ***/MORTALITY DATA NHANES/MORTALITY/MORTALITY LINKED.dta", replace


/*============================================================================
  SECTION 1 SUMMARY: 9 NHANES CYCLES USED
  
  Cycle       Years     N (approx)
  -------     -----     ----------
  Cycle 1     2001-02   ~11,000
  Cycle 2     2003-04   ~10,000
  Cycle 3     2005-06   ~10,000
  Cycle 4     2007-08   ~10,000
  Cycle 5     2009-10   ~10,000
  Cycle 6     2011-12   ~10,000
  Cycle 7     2013-14   ~10,000
  Cycle 8     2015-16   ~10,000
  Cycle 9     2017-18   ~10,000
  -------     -----     ----------
  TOTAL       2001-18   ~91,351 (as reported in manuscript)
  
  Survey weight formula: wtmec_18yr = wtmec2yr / 9
============================================================================*/


/*============================================================================
  SECTION 2: VARIABLE CREATION — BLOOD PRESSURE & STATIN
============================================================================*/

* --- 2a. Average SBP (mean of 2nd and 3rd readings per NHANES protocol) ---
egen sbp_avg = rowmean(bpxsy2 bpxsy3)
label variable sbp_avg "Average Systolic BP (2nd & 3rd readings)"


* --- 2b. Statin Flag (2007–2014 cycles) ---
* Prescription medicine files contain one row per drug per participant.
* We reshape to wide format and text-match on "STATIN" suffix.

drop if rxduse == 2           // Drop those not currently using any medication
drop rxduse
keep rxddrug seqn
sort seqn
by seqn: gen num = _n
reshape wide rxddrug, i(seqn) j(num)

gen statin_flag = 0
foreach var of varlist rxddrug* {
    replace statin_flag = 1 if regexm(`var', "STATIN$")
}


* --- 2c. Statin Flag (2001–2002 cycle — different variable names) ---
rename rxd030  rxduse
rename rxd240b rxddrug

drop if rxduse == 2
drop rxduse
keep rxddrug seqn
sort seqn
by seqn: gen num = _n
reshape wide rxddrug, i(seqn) j(num)

gen statin_flag = 0
foreach var of varlist rxddrug* {
    replace statin_flag = 1 if regexm(`var', "STATIN$")
}


/*============================================================================
  SECTION 3: MASTER VARIABLE HARMONIZATION
  
  Rename NHANES raw variable codes to meaningful labels for clarity.
  This step runs after all module files have been merged into the master file.
============================================================================*/

rename diabetes dmflag          // Preserve original before recode
rename *, lower
rename riagendr  gender
rename ridreth1  race
rename ridageyr  age
rename diq010    diabetes
rename bmxbmi    bmi
rename bpq020    htn
rename bpq050a   trhtn           // Currently on antihypertensive medication
rename smq020    smoker
rename lbdhdd    hdl
rename lbxtc     chol
rename mcq220    cancer
rename mcq160b   hf              // Ever told had congestive heart failure
rename mcq160c   cad             // Ever told had coronary heart disease
rename mcq160d   angina
rename mcq160e   mi
rename mcq160f   stroke
rename mcq160g   emphysema
rename dmdeduc2  eduyr
rename dmdmartl  marriage
rename statin_flag statin

sum                             // Check: initial N ≈ 91,351


/*============================================================================
  SECTION 4: EXCLUSION CRITERIA — PRIMARY PREVENTION COHORT
  
  Excludes participants with prevalent CVD at baseline (primary prevention 
  framework). Also removes implausible/refused/missing responses.
============================================================================*/

* --- 4a. Exclude participants with baseline CVD (CAD, HF, Stroke, MI) ---
* Codes: 1=Yes, 7=Refused, 9=Don't know, .=Missing
drop if inlist(cad,    1, 7, 9, .)
drop if inlist(chf,    1, 7, 9, .)
drop if inlist(stroke, 1, 7, 9, .)
drop if inlist(mi,     1, 7, 9, .)

* --- 4b. Recode current smoking: 1&2=Yes (current), 3=No, drop unclear ---
* smokenow: 1=every day, 2=some days, 3=not at all
drop if smokenow == 7 | smokenow == 9 | missing(smokenow)
replace smokenow = 1 if inlist(smokenow, 1, 2)
replace smokenow = 0 if smokenow == 3

sum                             // Check: N ≈ 19,368

* --- 4c. Drop missing key risk score inputs ---
drop if cancer  == 7 | cancer  == 9 | cancer  == .
drop if dm      == 3 | dm      == 7 | dm      == 9 | dm      == .
drop if trhtn   == 7 | trhtn   == 9 | trhtn   == .
drop if smoker  == 7 | smoker  == 9 | smoker  == .
drop if missing(hdl, chol, sbpavg)

sum                             // Check: final eligible cohort N ≈ 3,919
sum if cancer == 1              // Cancer survivor sub-cohort check


/*============================================================================
  SECTION 5: eGFR CALCULATION (CKD-EPI 2021 Equation)
  
  Required for the PREVENT score. Uses the race-free 2021 CKD-EPI formula.
  Reference: Inker LA et al., NEJM 2021.
============================================================================*/

gen female  = (gender == 2)
gen kappa   = cond(female, 0.7, 0.9)          // Sex-specific serum creatinine threshold
gen alpha   = cond(female, -0.241, -0.302)    // Sex-specific exponent
gen scr_k   = creat / kappa
gen min_scr = min(scr_k, 1)
gen max_scr = max(scr_k, 1)

gen egfr21 = 142 * (min_scr^alpha) * (max_scr^-1.200) * (0.9938^age) * cond(female, 1.012, 1)
label variable egfr21 "eGFR (CKD-EPI 2021, mL/min/1.73m²)"


/*============================================================================
  SECTION 6: PREVENT-SPECIFIC EXCLUSION CRITERIA
  
  PREVENT score is valid only within specific physiological ranges.
  These ranges differ from ASCVD, so PREVENT uses a separate sub-cohort.
  Reference: Khan SS et al., Circulation 2023.
============================================================================*/

drop if age  < 40  | age  > 79   ///
     | chol < 130  | chol > 320   ///
     | hdl  < 20   | hdl  > 100   ///
     | sbp  < 90   | sbp  > 200   ///
     | bmi  < 18.5 | bmi  > 40    ///
     | egfr21 < 15 | egfr21 > 150

summarize if cancer == 1          // PREVENT cancer sub-cohort N ≈ 429


/*============================================================================
  SECTION 7: BINARY VARIABLE RECODING FOR RISK SCORE INPUTS
============================================================================*/

gen female = .
replace female = 1 if gender == 2
replace female = 0 if gender == 1

gen black = .
replace black = 1 if race == 4     // Non-Hispanic Black (NHANES code 4)
replace black = 0 if race != 4

replace dm     = 1 if dm     == 1
replace dm     = 0 if dm     == 2
replace trhtn  = 1 if trhtn  == 1
replace trhtn  = 0 if trhtn  == 2
replace smoker = 1 if smoker == 1
replace smoker = 0 if smoker == 2

order female black age chol hdl sbpavg trhtn smoker diabetes


/*============================================================================
  SECTION 8: RISK SCORE CALCULATIONS

  All three scores require user-written Stata commands.
  Install with: ssc install ascvd / prevent10 / framingham
============================================================================*/

* --- 8a. ASCVD (ACC/AHA 2013 Pooled Cohort Equations) ---
ascvd, age(age) female(female) black(black) chol(chol) hdl(hdl) ///
       sbp(sbp_avg) trhtn(trhtn) smoker(smokenow) diabetes(dm)
rename ascvd10 ascvd
label variable ascvd "10-year ASCVD risk (%) — Pooled Cohort Equations 2013"


* --- 8b. PREVENT Score (AHA 2023) ---
prevent10, female(female) age(age) chol(chol) hdl(hdl) sbp(sbpavg) ///
           diab(dm) smoke(smokenow) bmi(bmi) gfr(egfr21) ///
           antihtn(trhtn) statin(statin)
rename ascvd10 prevent10
label variable prevent10 "10-year PREVENT CVD risk (%) — AHA 2023"


* --- 8c. Framingham Risk Score (D'Agostino et al. 2008) ---
gen male = (gender == 1)
framingham, male(male) age(age) sbp(sbpavg) trhtn(trhtn) smoke(smokenow) ///
            diab(dm) hdl(hdl) chol(chol)
gen fmg = risk10 * 100
label variable fmg "10-year Framingham CVD risk (%)"


/*============================================================================
  SECTION 9: SURVEY DESIGN & MORTALITY OUTCOME SETUP
  
  NHANES uses complex multistage probability sampling.
  Survey weights must be adjusted for the number of cycles pooled.
  MEC examination weight (WTMEC2YR) divided by number of cycles (9 here).
============================================================================*/

gen wtmec_18yr = wtmec2yr / 9     // Pooled weight across 9 cycles (2001–2018)

svyset [pweight=wtmec_18yr], singleunit(certainty) strata(sdmvstra) psu(sdmvpsu)

* --- CVD death definition (ICD-10: cardiovascular and cerebrovascular) ---
* ucod_leading: 1=Heart disease, 5=Cerebrovascular disease
gen cvd_death = inlist(ucod_leading, 1, 5)
label variable cvd_death "CVD mortality (NDI-linked, follow-up to Dec 31, 2019)"

* --- All-cause mortality ---
gen death_all = mortstat
label variable death_all "All-cause mortality (1=dead, 0=alive)"

* --- Survival analysis event indicator (CVD death) ---
gen event = (mortstat == 1 & cvd_death == 1)

* --- Set up survival time (months from NHANES exam to event/censoring) ---
stset permth_int, failure(event == 1)
stdescribe


/*============================================================================
  SECTION 10: OPTIMAL CUTPOINT ANALYSIS (YOUDEN INDEX)
  
  The Youden Index (J = Sensitivity + Specificity - 1) identifies the 
  cutpoint that maximizes the sum of sensitivity and specificity.
  Requires: ssc install cutpt
============================================================================*/

* --- Find optimal cutpoints for each score among cancer survivors ---
cutpt cvd_death ascvd    if cancer == 1, youden  // AUC ≈ 0.71; cutpoint ≈ 19.46%
cutpt cvd_death prevent10 if cancer == 1, youden  // AUC ≈ 0.71; cutpoint ≈ 11.92%
cutpt cvd_death fmg       if cancer == 1, youden  // AUC ≈ 0.68; cutpoint ≈ 30.25%


/*============================================================================
  SECTION 11: CATEGORICAL RISK GROUPS
  
  Each score categorized at three thresholds:
    (a) Standard clinical guideline threshold (7.5% or 10%)
    (b) High-risk threshold (20%)
    (c) Youden-optimized threshold (data-derived)
============================================================================*/

* --- 11a. ASCVD risk groups ---
gen ascvd_og = .
replace ascvd_og = 0 if ascvd < 7.5
replace ascvd_og = 1 if ascvd >= 7.5
label define ascvdog 0 "Low/Intermediate (<7.5%)" 1 "High/Very High (≥7.5%)"
label values ascvd_og ascvdog

gen ascvd_youden = .
replace ascvd_youden = 0 if ascvd < 19.46
replace ascvd_youden = 1 if ascvd >= 19.46
label define ascvdyouden 0 "Low/Intermediate (<19.46%)" 1 "High/Very High (≥19.46%)"
label values ascvd_youden ascvdyouden

gen ascvd_20 = .
replace ascvd_20 = 0 if ascvd < 20
replace ascvd_20 = 1 if ascvd >= 20
label define ascvd20 0 "Low/Intermediate (<20%)" 1 "High/Very High (≥20%)"
label values ascvd_20 ascvd20


* --- 11b. PREVENT risk groups ---
gen prevent_og = .
replace prevent_og = 0 if prevent10 < 7.5
replace prevent_og = 1 if prevent10 >= 7.5
label define preventlbl 0 "Low/Borderline Risk (<7.5%)" 1 "Intermediate/High Risk (≥7.5%)"
label values prevent_og preventlbl

gen prevent_youden = .
replace prevent_youden = 0 if prevent10 < 11.92
replace prevent_youden = 1 if prevent10 >= 11.92
label define preventyoudenlbl 0 "Low/Borderline Risk (<11.92%)" 1 "Intermediate/High Risk (≥11.92%)"
label values prevent_youden preventyoudenlbl

gen prevent_20 = .
replace prevent_20 = 0 if prevent10 < 20
replace prevent_20 = 1 if prevent10 >= 20
label define prevent20lbl 0 "Low/Intermediate (<20%)" 1 "High/Very High (≥20%)"
label values prevent_20 prevent20lbl


* --- 11c. Framingham risk groups ---
gen fmg_10 = .
replace fmg_10 = 0 if fmg < 10
replace fmg_10 = 1 if fmg >= 10
label define fmg10lbl 0 "<10%" 1 "≥10%"
label values fmg_10 fmg10lbl

gen fmg_20 = .
replace fmg_20 = 0 if fmg < 20
replace fmg_20 = 1 if fmg >= 20
label define fmg20lbl 0 "<20%" 1 "≥20%"
label values fmg_20 fmg20lbl

gen fmg_youden = .
replace fmg_youden = 0 if fmg < 30.25
replace fmg_youden = 1 if fmg >= 30.25
label define fmgylbl 0 "<30.25%" 1 "≥30.25% (Youden-optimized)"
label values fmg_youden fmgylbl


/*============================================================================
  SECTION 12: ROC / AUC COMPARISON (DeLong Non-Parametric Method)
  
  Compares standard, high-risk, and Youden-optimized cutpoints using roccomp.
  AUCs compared using DeLong non-parametric method (default in Stata).
============================================================================*/

* --- 12a. PREVENT: AUC comparison across thresholds ---
roccomp cvd_death prevent_og prevent_20 prevent_youden if cancer == 1

* --- 12b. ASCVD: AUC comparison across thresholds ---
roccomp cvd_death ascvd_og ascvd_20 ascvd_youden if cancer == 1

* --- 12c. Framingham: AUC comparison across thresholds ---
roccomp cvd_death fmg_10 fmg_20 fmg_youden if cancer == 1


/*============================================================================
  SECTION 13: SENSITIVITY & SPECIFICITY (SURVEY-WEIGHTED)
============================================================================*/

* --- PREVENT ---
svy, subpop(if cvd_death == 1): tabulate prevent_og    // Sensitivity
svy, subpop(if cvd_death == 1): tabulate prevent_20
svy, subpop(if cvd_death == 0): tabulate prevent_og    // Specificity
svy, subpop(if cvd_death == 0): tabulate prevent_20

* --- ASCVD ---
svy, subpop(if cvd_death == 1): tabulate ascvd_og
svy, subpop(if cvd_death == 1): tabulate ascvd_20
svy, subpop(if cvd_death == 0): tabulate ascvd_og
svy, subpop(if cvd_death == 0): tabulate ascvd_20

* --- Framingham ---
svy, subpop(if cvd_death == 1): tabulate fmg_10
svy, subpop(if cvd_death == 1): tabulate fmg_20
svy, subpop(if cvd_death == 0): tabulate fmg_10
svy, subpop(if cvd_death == 0): tabulate fmg_20


/*============================================================================
  SECTION 14: SOMERS' D / C-STATISTIC
  
  C-statistic = (Somers' D + 1) / 2
  Jackknife standard errors used for variance estimation.
  Requires: ssc install somersd
============================================================================*/

* --- PREVENT ---
somersd cvd_death prevent_youden if cancer == 1
somersd cvd_death prevent_og     if cancer == 1

* --- ASCVD ---
somersd cvd_death ascvd_youden   if cancer == 1
somersd cvd_death ascvd_og       if cancer == 1

* --- Framingham ---
somersd cvd_death fmg_youden     if cancer == 1
somersd cvd_death fmg_10         if cancer == 1

* --- Survey-weighted AUC using somersd ---
svyset [pweight=wtmec_18yr]
somersd cvd_death i.prevent_og [pw=wtmec_18yr] if cancer == 1, transf(c)
matrix b = e(b)
local weighted_auc = b[1,1]
display "Weighted AUC for PREVENT = " `weighted_auc'


/*============================================================================
  SECTION 15: RISK RATIO ESTIMATION (SURVEY-WEIGHTED POISSON REGRESSION)
  
  Used to estimate relative risk (RR) — appropriate for common binary 
  outcomes where logistic OR overestimates RR.
  Requested by reviewers as an alternative to OR.
============================================================================*/

svy: poisson cvd_death i.fmg_youden    if cancer == 1, irr
svy: poisson cvd_death i.ascvd_youden  if cancer == 1, irr
svy: poisson cvd_death i.prevent_youden if cancer == 1, irr

* --- Risk in low-risk group: standard vs. Youden cutoff ---
* This addresses whether Youden cutoff misclassifies low-risk patients
svy: mean cvd_death if cancer == 1 & prevent_og == 0
scalar risk_low_og   = r(mean)

svy: mean cvd_death if cancer == 1 & prevent_youden == 0
scalar risk_low_youd = r(mean)

display "Risk in low-risk group (standard 7.5%): " risk_low_og
display "Risk in low-risk group (Youden):         " risk_low_youd
display "Risk Ratio (Youden vs standard):         " risk_low_youd / risk_low_og


/*============================================================================
  SECTION 16: COMPETING RISKS ANALYSIS
  
  Non-CVD deaths are a competing risk for CVD mortality.
  Fine-Gray subdistribution hazard model (stcrreg) accounts for this.
============================================================================*/

gen crisk = .
replace crisk = 1 if mortstat == 1 & cvd_death == 1   // CVD death (event of interest)
replace crisk = 2 if mortstat == 1 & cvd_death == 0   // Non-CVD death (competing event)
replace crisk = 0 if mortstat == 0                    // Censored (alive)

drop if missing(permth_int)

stset permth_int, failure(crisk == 1)

* --- Fine-Gray competing risks regression ---
stcrreg ascvd,    compete(crisk == 2)
stcrreg prevent10, compete(crisk == 2)


/*============================================================================
  SECTION 17: COX PROPORTIONAL HAZARDS REGRESSION
  
  Time-to-event analysis: months from NHANES exam to CVD death or censoring.
  Survey-weighted Cox models to account for complex sampling design.
============================================================================*/

stset permth_int, failure(event == 1)

svy, subpop(cancer): stcox ascvd
svy, subpop(cancer): stcox prevent10

* --- Kaplan-Meier survival curve by statin use ---
stset permth_int, failure(death_all == 1)

sts graph, by(statin) ///
    risktable xlabel(0(50)250) ///
    title("Overall Survival by Statin Use") ///
    legend(order(1 "No statin" 2 "Statin"))

sts test statin     // Log-rank test

stcox statin age gender smoker
stphtest, detail    // Test proportional hazards assumption


/*============================================================================
  SECTION 18: MISSING DATA HANDLING
  
  Recode implausible NHANES refusal/unknown codes to system missing.
  NHANES codes: -9=Don't know, -8=Refused, -7=N/A; 7=Refused, 9=Don't know
============================================================================*/

replace pyunbl42 = . if pyunbl42 < 0
replace sex      = . if sex      < 0
replace region   = . if region   < 0
replace hideg    = . if hideg    < 0
replace marry    = . if marry    < 0
replace diabetes = . if diabetes < 0
replace hibpdx   = . if hibpdx   < 0
replace choldx   = . if choldx   < 0
replace asthdx   = . if asthdx   < 0
replace exercise = . if exercise < 0
replace bmi      = . if bmi      < 0
replace hideg    = . if hideg    == 8   // Invalid code
replace marry    = . if marry    == 6   // Invalid code


/*============================================================================
  SECTION 19: LASSO VARIABLE SELECTION
  
  Exploratory variable selection using LASSO logistic regression.
  Identifies strongest predictors of CVD death in cancer survivors.
============================================================================*/

lasso logit cvd_death age gender bmi race creat hdl chol eduyr albumin ///
            emphysema if cancer == 1
lassocoef, display(coef, eform)


/*============================================================================
  SECTION 20: DECISION CURVE ANALYSIS (DCA)
  
  Evaluates clinical net benefit of risk score across probability thresholds.
  Useful to assess whether Youden-optimized scores add clinical value.
  Requires: ssc install dca
============================================================================*/

preserve
    keep if cancer == 1
    keep if !missing(cvd_death, prevent10, prevent_youden)
    
    gen prevent10_p = prevent10 / 100    // Convert % to proportion for DCA
    
    dca cvd_death, ///
        predictors(prevent10_p) ///
        probcut(0.05(0.01)0.30) ///
        graph
restore


/*============================================================================
  SECTION 21: TABLE 1 — DESCRIPTIVE STATISTICS
  
  Unweighted counts (raw N) from tabulate/summarize.
  Survey-weighted proportions from svy: commands for manuscript reporting.
============================================================================*/

display "=== TABLE 1: DESCRIPTIVE STATISTICS (Cancer Survivors) ==="

* --- Categorical variables ---
tabulate sex        if cancer == 1
tabulate race       if cancer == 1
tabulate eduyr      if cancer == 1
tabulate marry      if cancer == 1
tabulate trhtn      if cancer == 1
tabulate htn        if cancer == 1
tabulate emphysema  if cancer == 1
tabulate dm         if cancer == 1
svy: tabulate smokenow if cancer == 1

* --- Continuous variables ---
summarize age bmi sbp_avg chol hdl indfmpir if cancer == 1

/*============================================================================
  END OF ANALYSIS FILE
  
  Output summary (verified results from manuscript):
  
  ASCVD cohort (N=634):
    - Standard (7.5%): AUC = 0.56 (95% CI 0.53–0.59)
    - Youden (19.46%): AUC = 0.68
  
  PREVENT cohort (N=429):
    - Standard (7.5%): AUC = 0.64
    - Youden (11.92%): AUC = 0.71
  
  Framingham cohort (N=634):
    - Standard (10%):  AUC = 0.53 (95% CI 0.49–0.57)
    - Youden (30.25%): AUC = 0.68
  
  Key finding: Youden-optimization increased low-risk group mortality 
  from 2.8% to 4.1% (RR=1.47), indicating statistical improvement at 
  the cost of clinical reclassification.
============================================================================*/
