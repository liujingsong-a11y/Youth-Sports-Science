# Post-hoc rank-definition falsification and similarity
The original strictly-higher peer proportion is not a robust generic relative rank effect: adding half of tied peers (midrank) materially reduces the original association, with nominal CI including zero in HBSC 2018, HBSC 2022 and PISA 2025 on the primary social outcomes; PISA 2022 retains a negative result. Therefore do not claim rank independently causes exclusion. In a subsequent exploratory model, include the weighted same-frequency peer proportion (per 10pp) jointly with midrank, mean peer frequency, categorical own frequency and the original controls. The tie term is a conditional distributional association; not actual friendship, homophily behavior, observed comparison, or causal effect. A second analysis uses disjoint peer halves. This is post-hoc, even with within-family Holm correction; requires independent validation. Direct item-scale robustness excludes loneliness from PISA belonging and uses complete items, which changes samples substantially in PISA 2022.
```
OPENBLAS_NUM_THREADS=1 python src/peer_context/item_robustness.py PISA2022 PISA2025
OPENBLAS_NUM_THREADS=1 python src/peer_context/rank_ties.py HBSC2018 HBSC2022 PISA2022 PISA2025
OPENBLAS_NUM_THREADS=1 python src/peer_context/tie_model.py HBSC2018 HBSC2022 PISA2022 PISA2025
OPENBLAS_NUM_THREADS=1 python src/peer_context/tie_split.py HBSC2018 HBSC2022 PISA2022 PISA2025
python src/peer_context/tie_holm.py
```
Prior theory: de la Haye et al. (2011) Soc Sci Med 73:719–728, doi:10.1016/j.socscimed.2011.06.023, observed friendship selection on similar PA and peer influence in a longitudinal network; PMC3362907 found influence but not selection by activity in children. School-wide sampled frequency similarity is not friendship network homophily. No priority or mechanism claim. All outputs here are school/system-aggregate model coefficients, not individual data.
