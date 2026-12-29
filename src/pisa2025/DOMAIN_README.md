# Paired outcome comparison, PISA 2022 and 2025
Run from project root after following BULLY_README.md through bully_fit.py for both years. Use the OECD student files only. The attached package includes the previous scripts and aggregate data. No respondent records are distributed.

    export OPENBLAS_NUM_THREADS=1
    for y in 2022 2025; do
      python src/pisa2025/domain_items.py $y
      python src/pisa2025/domain_fit.py $y
    done
    python src/pisa2025/domain_pool.py

These are repeated cross-sections, not longitudinal data. Within each system and cycle the contrast is the adjusted sport vs zero difference among students reporting at least one of four peer victimization experiences several times per month or more, minus that same sport difference among other students. The paired outcome contrast subtracts the interaction for school belonging from the interaction for life satisfaction. Standardize by each outcome's weighted population SD within the estimation sample. Comparison in SD units is descriptive. Equal effect sizes on different measures need not indicate the same practical importance. Sport refers to the two reported before/after school time slots, not participation on a team or a new exercise program.

Main model uses identical records to previous binary analysis. Student weights, school fixed effects, age, grade, gender and ESCS. Within every one of 80 BRR replicates (assumed Fay .5) both outcomes, normalizations and their difference are computed together. The program checks both unstandardized estimates and SEs against the prior script at tolerance 1e-7 for every eligible system. Sensitivity estimates use final weights only. Pool paired system estimates equally with t intervals and 5000 system bootstrap draws. In the change rows n and frequent are placeholders (0), because systems are paired across years, not respondents. Holm correction across all year-specific reported tests, separately for change rows. Model selection was exploratory and correction does not cover prior projects. No causal inference, no test of measurement invariance or individual change. No new ethics exemption is implied.

Main requires a valid loneliness item. Expanded removes that requirement within initially eligible systems. Strict uses school-by-victimization intercepts, sport-by-covariate and victimization-by-covariate terms. Overlap further restricts to schools containing all four cells. Weekly raises the victimization threshold. Rank uses unweighted midranks before weighted standardization. Frequency is per two sport slots. Single-item fits use main respondents with each valid item.
Items models require Q06 and >=4 of Q01–05 valid. Reverse Q02,03,05 so high always indicates stronger belonging. Average available responses. raw6 includes Q06, omit_lonely excludes Q06, positive uses Q02/03/05, negative uses Q01/04/06. These are sensitivity measures, not replacements validated against OECD scaling. In 2022 many respondents have five of six records. Do not force full completion. OECD 2022 framework discusses within-construct sampling. See https://www.oecd.org/en/publications/pisa-2022-results-volume-ii_a97db61c-en/full-report/component-15.html .

## 结果摘要
48个共同教育系统，两轮分别271962、326490人。生活满意度与官方归属感指数的交互系数之差为0.0977和0.1082个标准差，Holm校正后p=0.0074和0.00055。两轮之差0.0105，95%区间[-0.0441,0.0651]。32个系统两轮均为正。校内进一步分层估计为0.0882和0.0876。主分析254个系统年度结局系数及对应标准误与前一版结果一致，最大绝对误差小于4e-13。
同一题项样本用官方指数得到0.0977和0.1077，改用六题可用题均分得到0.0469和0.0458，后者经多重校正不显著。计分方式改变带来的差别在两轮均显著。只删除孤独题对均分模型的影响接近零。无法据此判定哪个计分方式更准确，也无法证明运动具有特异性心理保护机制。建议以生活满意度关联为主，跨结局比较为测量敏感性结果。分析为探索性，未经独立外部验证。
