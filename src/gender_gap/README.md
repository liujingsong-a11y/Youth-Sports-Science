# Exploratory activity sex-gap decomposition (2027-01-01)

Run at repository root with Python 3.12, numpy, pandas, scipy, pyreadstat. No individual data are committed.
Place authorized GSHS survey DTA files under `data/raw/gshs/`, HBSC Allrounds_CSV.zip under `raw/` and OECD PISA student questionnaire SAV under `data/raw/pisa/`.
GSHS data sources: https://extranet.who.int/ncdsmicrodata/index.php/collections/GSHS/about
HBSC: https://www.hbsc.org/data/ (respect conditions associated with authorized files).
PISA 2025: https://www.oecd.org/en/data/datasets/pisa-2025-database.html ; archive https://webfs.oecd.org/pisa2022/2025/CY09_MS_STU_PUF.zip
Run:
```
OPENBLAS_NUM_THREADS=1 python src/gender_gap/analyze.py gshs hbsc
python src/gender_gap/paired.py
python src/gender_gap/sex_trend.py
OPENBLAS_NUM_THREADS=1 python src/gender_gap/analyze.py pisa
```

Each unit's sampling-weighted male minus female mean is estimated independently. The primary cross-unit mean is equal-weighted with a t interval over survey units, not a global population average. For raw gaps, two-stage normal-normal hierarchical random effects with known first-stage design variance estimated by REML and modified Hartung-Knapp t intervals are provided. GSHS stratified PSU linearization (singleton stratum grand centering); HBSC cluster-level linearization without unavailable strata; PISA 80 Fay BRR replicates (factor 1/20) for marginal gaps if present/finite; within-cluster fixed effects use linearization, not BRR. No claims that these approximate methods reproduce each agency's exact variance for every estimate. Decomposition uncertainty is between-system t intervals, not within-system full replicate-weight variance. Individual-level models are descriptive weighted linear models, not causal models.

Let p=P(Y>0), m=E(Y|Y>0), then gap=p_m*m_m-p_f*m_f; symmetric participation contribution=(p_m-p_f)*(m_m+m_f)/2 and positive-frequency contribution=(m_m-m_f)*(p_m+p_f)/2. The exact identity is checked for every fit. GSHS/HBSC Y = number of days with 60 min physical activity, zero does NOT mean no movement or sport. GSHS PE and commuting frequencies and HBSC leisure vigorous exercise overlap conceptually with activity outcomes, so Oaxaca composition terms are descriptive, not mediation or causal attribution. Symmetric Oaxaca composition and coefficient terms are calculated from sex-specific weighted linear regressions, using the mean of coefficients and covariate distributions respectively. PISA before/after top-coded frequencies are added as slots, not unique days, MVPA or duration. Separate complete cases; sensitivity uses minimum covariates, GSHS national-only and alternative domain coding, HBSC agecat=2. HBSC paired comparisons match country/region codes using independent repeated cross-sections. All analyses exploratory; t intervals nominal, no multiplicity corrections. Site-level intermediate tables generated locally; summaries committed. Source data and school IDs not committed.

Literature overlap check (non-systematic web search, not proof of novelty):
- Ricardo et al. 2022 J Sport Health Sci doi:10.1016/j.jshs.2022.01.007 already estimated GSHS sex gaps and random-effects meta-analysis.
- PMID 41887184 already examined commuting and PA gender differences in 73 LMICs.
- PMID/PMC9432058 already examined PE and PA in 50 LMICs.
- WHO HBSC 2021/22 physical activity report already reports sex differences and trends: https://data-browser.hbsc.org/topics/physical-activity/
- OECD PISA 2015 Results Vol III already describes before/after-school exercise sex differences.
- doi:10.1080/15140326.2025.2581914 already applies Oaxaca-Blinder decomposition to adult physical activity; method is not novel.
Specific cross-survey positive-frequency/participation decomposition and matched temporal contrast were not found in initial searches; systematic indexing search is still required. No causal or publication priority claim.
Ethics: GSHS anonymous voluntary survey; PISA public-use data protection terms; HBSC authorized access terms. Local IRB determination and original country-level protocol details must be checked before submission.
