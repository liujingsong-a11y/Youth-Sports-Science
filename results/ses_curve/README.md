# Exact ordinal activity frequency and socioeconomic social integration gaps (exploratory, 2027-01-02)

Run from repository root with private source files in locations specified in src/ses_equity/analyze.py:
```sh
OPENBLAS_NUM_THREADS=1 python src/ses_equity/frequency_curve.py HBSC2018 HBSC2022 PISA2022 PISA2025
python src/ses_equity/frequency_summary.py
```
PISA uses school belonging (BELONG); HBSC uses mean of three classmate support/acceptance items (reversed). Outcomes standardized within eligible system sample using final weights. SES extremes (PISA weighted system bottom/top quintiles (20th and 80th percentile cutoffs); HBSC relative FAS categories) only. School/cluster FE, age/sex controls and interactions; clusters with both SES groups and >=5 complete cases, systems >=400 and >=20 clusters, each exact SES-frequency cell >=10. PISA 0–10 is the sum of ordinal before/after-school activity categories, not days or minutes. HBSC is 0–7 days of 60-minute activity. PISA uses all 80 Fay BRR weights (factor 1/20); HBSC uses 120 cluster multiplier replicates (approximate, because full strata unavailable). Country/system random-effects summaries and equal-system sensitivity. Timing indicators included jointly additively, holding other timing frequency fixed; not an equal-total or causal comparison.

High-low is mean gap at levels 6–10 minus mean gap at levels 0–1 in PISA; levels 5–7 minus 0–1 in HBSC. Exact curve projected on ordinal levels to estimate linear slope (not a constant per minute effect). First wave selects lowest equal-system piecewise SSE knot; second tests same knot. Holm correction within stated families, not all exploratory tests. Matched system summaries treat systems equally and average waves; not longitudinal individuals. Omnibus nonlinearity uses system-level Hotelling test.

## Findings
- PISA 2022: 118854, 47 systems, high-low gap contrast 0.11468 SD [0.06493,0.16442], Holm p=0.000058; linear 0.01229 [0.00606,0.01852].
- PISA 2025: 128769, 50 systems; high-low 0.06066 [0.01088,0.11045], Holm p=0.02286; linear 0.00725 [0.00171,0.01280], Holm p=0.02286. Common 35 systems equal-weight average high-low 0.05556 [0.00867,0.10245]. Only 12 systems positive both waves for high-low. No universal pattern.
- HBSC 2018 (42125,31) and 2022 (61071,33) high-low 0.07183 [-0.01130,0.15496] and 0.06768 [-0.00111,0.13648]; both nonsignificant, and linear slopes fail Holm. Not independent cross-survey confirmation.
- PISA discovery knot 5: 2022 hinge -0.02375, Holm p=0.0674; 2025 hinge -0.01559, Holm p=0.7536. No stable threshold. Omnibus nonlinear p=0.00586 vs 0.12983.
- Timing: PISA 2022 (160858,77 systems) after-minus-before slope 0.03458 [0.01817,0.05099], Holm p=0.000073; 2025 (167265,76) 0.00474 [-0.01460,0.02407], Holm p=0.949. No replicated differential timing association.
- Life satisfaction PISA 2025 slope and high-low also significant; 2022 not. Cannot claim belonging-specific effect without paired direct outcome contrast.
- Closest literature: OECD PISA 2015 Results Vol III (physical activity timing and SES, well-being); The gendered playing field (Social Science & Medicine 2022; family SES/gender inequality and out-of-school PA); Trends in social inequality in physical inactivity among Danish adolescents 1991–2014. Related but different estimands, no exhaustive proof of novelty.

This is a cross-sectional exploratory association, not evidence that increasing activity causes inequality. Self-reports, residual confounding, sparse-cell exclusions, missingness, measurement differences and exploratory multiplicity limit generalizability. Do not proceed to top-journal causal claim or threshold story. Only code and aggregate summaries are committed, no individual records.
