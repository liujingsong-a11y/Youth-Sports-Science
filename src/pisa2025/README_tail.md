# PISA 2022/2025 · 运动、同伴侵害与低生活满意度

48 个共同教育系统，2022 年 271,962 人、2025 年 326,490 人。两轮横截面各自回归。使用 OECD 公开学生文件，未上传学生记录。零报告指典型上学周上学前和放学后均未报告锻炼或体育运动，不涵盖所有活动。四项校园同伴侵害中任一项每月至少几次为频繁组。生活满意度 0–4 分按 OECD 口径归为低满意度，无临床诊断含义。

## 主要结果

调整后低满意度比例，有报告减去零报告，单位为百分点。

|年份|较少或未受侵害|频繁组|差中之差 (95% CI)|90项 Holm 校正 p|
|---|---:|---:|---:|---:|
|2022|−6.32|−9.30|−2.98 (−4.65, −1.31)|0.0377|
|2025|−4.16|−7.93|−3.76 (−5.08, −2.45)|<0.001|

以同一模型在各受侵害组内标准化，频繁组与其余学生的低满意度比例比之比为 1.080 (1.007–1.158)、1.048 (0.984–1.115)。频繁组零报告者中低满意度比例较高。绝对差异更大，不代表相对关联更强。分组比例为系统等权算术均值，比例比为系统几何均值。结果不支持声称运动的因果保护效果。

把生活满意度写作 5 + max(Y−5,0) − max(5−Y,0)。低分段贡献为0.139和0.156分，分别占总分交互系数的83%和75%。该比例是系统平均系数之比，无因果或个体解释。将8至10分合并后，交互为0.164和0.210分，表明结果不依赖最高几个分值的区分。无法排除其他量表边界、选择、反向因果及自报偏差。29/48个系统低满意度绝对交互在两年均为负。更严格校内分层的2022年结果未通过90项校正。

## Reproduction

From the repository root use the official student SPSS files from https://webfs.oecd.org/pisa2022/index.html . Extract into data/raw/pisa2022/CY08MSP_STU_QQQ.SAV and data/raw/pisa2025/CY09_MS_STU_PUF.sav. Use a clean working tree and do not commit microdata or caches. Run in Python 3.12 with the packages in src/pisa2025/requirements.txt.

    mkdir -p results/pisa2025
    export OPENBLAS_NUM_THREADS=1
    for y in 2022 2025; do
      python src/pisa2025/bully_extract.py $y
      python src/pisa2025/bully_fit.py $y
      python src/pisa2025/tail_fit.py $y
    done
    python src/pisa2025/tail_pool.py
    python src/pisa2025/tail_scale.py

See BULLY_README.md for the shared data and fixed effects specification. Use the common panel from the any-sport models, including valid loneliness and belonging scores. The primary linear probability models have school intercepts, sex, grade, age and ESCS. Strict models have school-by-victimization intercepts plus covariate interactions with exposure and victimization. Weekly changes the frequency definition in the fixed panel. The main linear results use 80 Fay BRR replicates (factor .05) for system SEs. All pooled intervals describe between-system variation with equal system weights. System bootstrap uses 5000 draws. Sensitivities and profiled Poisson regression use final weights, not replicate SEs. Check the 2025 technical manual and institutional ethics requirements before publication.

In tail_summary, le0–le9 are cumulative probabilities, life is the original mean, cap8 is min(Y,8), shortfall5 is max(5−Y,0), above5 is max(Y−5,0). logPR is the log prevalence ratio from a school fixed-effect Poisson model. Holm adjustment covers 90 comparisons in this file, including correlated cutoffs. In tail_scale_summary columns labelled log_* are exponentiated log contrasts from the same linear model standardized over each group's observed covariate distribution. Additional scale comparisons are exploratory with nominal intervals. No preregistration or external replication is claimed. tail_descriptive gives unadjusted system averages. Use tail_scale_summary for adjusted proportions. The ten cumulative slopes reconstruct the mean slope exactly in every replicate. Estimates and SEs for the original outcome are checked against the preceding analysis.
