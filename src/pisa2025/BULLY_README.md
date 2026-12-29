# Sports, frequent peer victimization and student well-being
Exploratory repeated cross-sections, OECD PISA 2022/2025. Official SPSS data https://webfs.oecd.org/pisa2022/index.html. From project root install src/pisa2025/requirements.txt, run bash src/pisa2025/download_2022.sh and bash src/pisa2025/download.sh (or extract only the 2025 student questionnaire SAV to data/raw/pisa2025). Original individual records are not distributed. Run:

    mkdir -p results/pisa2025
    export OPENBLAS_NUM_THREADS=1
    for y in 2022 2025; do
      python src/pisa2025/bully_extract.py $y
      python src/pisa2025/bully_fit.py $y
      python src/pisa2025/bully_threshold.py $y
    done
    python src/pisa2025/bully_pool.py
    python src/pisa2025/bully_threshold_pool.py
    python src/pisa2025/bully_verify.py

ST038Q04/05/07/08NA ask about mockery, threats, hitting/pushing and rumours in school over 12 months. Require valid responses to all four, classify any response 3–4 (several times a month or more) vs 1–2, weekly sensitivity uses 4. This operational definition does not establish power imbalance. Sport exposure is ST294Q05JA + ST295Q05JA, minus 2, each 0–5 (top-coded) days of exercise/sports before or after school in a typical school week. Days can overlap. Zero does not exclude PE, weekend or other exercise. Life satisfaction ST016Q01NA 0–10, lonely ST034Q06TA agreement binary, BELONG WLE overlaps with loneliness. Do not infer depression or diagnostic status. Age, grade, self-reported binary gender ST004D01T, ESCS, school FE. Complete records only. Compare frequent minus less frequent victimization slopes. Main slopes per two reported slots, any contrasts >0 with 0. Life_full omits secondary outcome completeness criterion. Strata permits school-by-victim intercepts and covariate interactions. Redundant controls handled by least squares, verify exposure terms estimable. Minimum system N 500 and 80 per victimization group, any model additionally >=20 per cell. Post hoc threshold models require 500 and 20 per cell. First_vs_zero models a piecewise linear contrast, per_two_more the gradient above zero. Categorical bins are exploratory.

Per-system final weights and 80 BRR Fay replicates with factor 0.05 in bully_fit. Independently verified estimates and SEs in 15 system-year samples. Post hoc threshold models use final weights only. Summary intervals use between-system t variation, systems equally weighted. Common panels are model-specific. Cross_r and concordant always refer to paired systems. Holm across 13 tests per year/subset in initial models and separately across 24 post hoc tests. No correction across other research projects or prior exploratory searches. Results are hypothesis-generating. Country sampling, reporting, school selection, reverse causation, nonresponse, bounded satisfaction scale, residual confounding and lack of measurement invariance testing limit inference. Verify cycle-specific technical documentation and local ethics and data terms before submission. Related prior work PMID 32312695. No claim of first discovery.

48 shared systems, N 271962 and 326490. Any exercise vs zero, difference in adjusted life satisfaction contrasts +0.167 and +0.208. Only 26 systems show positive differences in both years, cross-system correlation -0.015. No consistent incremental gradient above zero. Weekly definition supports the average binary contrast, strict 2022 post hoc model loses significance after Holm. No causal protection or intervention threshold established.
