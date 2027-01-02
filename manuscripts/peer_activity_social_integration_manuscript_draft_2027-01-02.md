# Shared Activity Patterns and Adolescent Social Integration: Cross-National Evidence from PISA and HBSC

**Working manuscript draft — 2 January 2027**  
**Status:** Results-led manuscript draft for internal review; not submission-ready until survey-design and reproducibility checks listed below are completed.

## Abstract

### Background
Research on adolescent physical activity has predominantly focused on individual activity volume. Less is known about whether the distribution of activity within a sampled school or class context—particularly the extent to which students report activity frequencies similar to those of other sampled students—is associated with social integration.

### Methods
We conducted separate cross-sectional analyses of PISA 2022 and 2025 and HBSC 2018 and 2022. Individual activity was measured using each survey's available instrument; the measures are not equivalent and were not pooled at the respondent level. For each school or sampling cluster, we estimated the leave-one-out weighted proportion of other sampled students reporting the same activity-frequency category. The exact-match proportion was entered alongside the contextual mean and the individual's within-group midrank, with adjustment for individual activity category, age, sex, individual socioeconomic position, group socioeconomic composition, and group sex composition. Country/system-specific weighted regressions with cluster-robust variance were synthesized using random-effects meta-analysis. Holm correction was applied to the prespecified 18-test core family of exact-match associations across datasets and outcomes.

### Results
The exact-match proportion was positively associated with life satisfaction in all four survey waves: random-effects estimates per 10-percentage-point increase were 0.020 (95% CI 0.010 to 0.030) in HBSC 2018, 0.015 (0.005 to 0.026) in HBSC 2022, 0.022 (0.008 to 0.036) in PISA 2022, and 0.018 (0.007 to 0.029) in PISA 2025. It was also positively associated with classmate support in HBSC 2018 (0.015, 95% CI 0.010 to 0.020) and HBSC 2022 (0.018, 0.013 to 0.023), and school belonging in PISA 2022 (0.013, 0.008 to 0.017) and PISA 2025 (0.009, 0.004 to 0.014). Associations with loneliness were negative in HBSC 2022 (-0.005, -0.007 to -0.003), PISA 2022 (-0.004, -0.006 to -0.002), and PISA 2025 (-0.003, -0.004 to -0.001). The exact-match associations survived Holm correction within the prespecified 18-test core family. However, they did not all survive the broader 54-test sensitivity family; exact-match results in HBSC 2014 and PISA 2025 were among those not surviving the broader correction. The estimates are small and observational.

### Conclusions
Across four survey waves, greater activity-frequency similarity among sampled school/cluster peers was consistently associated with more favorable social-integration indicators, conditional on individual activity and group activity context. The findings support studying the social context and distribution of adolescent activity, rather than activity volume alone. They do not establish peer influence, friendship similarity, social-comparison mechanisms, or causal effects. The interpretation is limited by cross-sectional designs, non-equivalent activity measures, imperfect alignment of school/class clusters, and incomplete replication-weight and stratification-based variance estimation.

**Keywords:** adolescent physical activity; peer context; activity similarity; school belonging; classmate support; loneliness; PISA; HBSC; cross-national research

---

## 1. Introduction

Adolescent physical activity is commonly studied as an individual behavior, with research emphasizing activity frequency, duration, sports participation, and associations with physical and psychological health. This individual-level focus is important but may overlook the social context in which activity occurs. Adolescents are embedded in school and classroom environments where activity patterns are distributed across groups. Students may therefore experience not only their own activity level but also a group context characterized by greater or lesser similarity in activity frequency.

The social relevance of activity may not be reducible to the average activity level of a school or class. Two groups can have the same average activity while differing in how activity is distributed among students. In one group, students may report similar activity frequencies; in another, the same average may arise from a mixture of highly active and minimally active students. These distributions may correspond to different social environments, although cross-sectional survey data cannot identify the mechanisms that produce them.

Prior work has examined individual physical activity in relation to life satisfaction, loneliness, school connectedness, and peer relationships. Research has also considered peer norms, social comparison, and homophily in physical activity. The present study does not claim that these broad relationships are new. Instead, it asks a narrower question: after accounting for the individual's own activity, the group's average activity, and measured group composition, is the proportion of sampled peers with the same activity-frequency category associated with adolescents' social-integration outcomes?

This question distinguishes three dimensions:
1. **Individual activity:** the respondent's own reported activity frequency.
2. **Group activity context:** the weighted mean activity level among other sampled students in the same school or sampling cluster.
3. **Activity-frequency similarity:** the weighted proportion of other sampled students reporting the same activity category as the respondent.

The third dimension is the primary focus. It captures a distributional feature of the sampled group, not actual friendship ties, perceived norms, or direct social interaction. We refer to it as *activity-frequency similarity* rather than friendship homophily or peer influence.

We use two large international student-survey programmes, PISA and HBSC, across four survey waves. The surveys provide complementary social outcomes: PISA measures school belonging and life satisfaction, whereas HBSC measures classmate support and life satisfaction, with a harmonized loneliness measure available in the more recent wave. The measures and sampling clusters differ; analyses are therefore conducted separately by survey and wave, and consistency is assessed across estimates rather than by pooling individual records.

### Research questions
- **RQ1:** Is the within-school/cluster proportion of students sharing an individual's activity-frequency category associated with social-integration outcomes after adjustment for individual activity and group mean activity?
- **RQ2:** Are these associations directionally consistent across PISA 2022, PISA 2025, HBSC 2018, and HBSC 2022?
- **RQ3:** Do the associations persist under alternative definitions of group similarity, group-size thresholds, split-sample peer-context construction, and multiple-testing correction?

We hypothesize that activity-frequency similarity will show a positive association with favorable social-integration outcomes and a negative association with loneliness. These are associational hypotheses, not causal predictions.

## 2. Methods

### 2.1 Data sources and analytic samples
We analyzed PISA 2022 and 2025 student public-use files and HBSC 2018 and 2022 student data. Raw individual-level files remain in the authorized local project environment and are not committed to the public repository. The exact outcome-specific analytic sample sizes vary because of item nonresponse and country/system coverage.

The repository's main M4 results indicate:
- HBSC 2018: life satisfaction, n=189,915 across 47 systems; classmate support, n=179,294 across 45 systems.
- HBSC 2022: life satisfaction, n=217,932 across 43 systems; loneliness, n=215,003 across 42 systems; classmate support, n=214,191 across 43 systems.
- PISA 2022: school belonging, n=496,019 across 76 systems; life satisfaction, n=444,906 across 71 systems; loneliness, n=418,517 across 77 systems.
- PISA 2025: school belonging, n=520,159 across 76 systems; life satisfaction, n=472,813 across 77 systems; loneliness, n=539,870 across 82 systems.

These are outcome-specific complete-case totals across country/system analyses, not unique longitudinal participants. PISA and HBSC are repeated cross-sectional surveys; the same individuals are not followed over time.

### 2.2 Measures

#### Individual physical activity
PISA activity exposure was constructed from the available before-school and after-school activity frequency items (ST294Q05JA and ST295Q05JA), summed after recoding to a 0–10 category scale. This represents reported frequency slots and must not be interpreted as unique days or minutes of moderate-to-vigorous physical activity.

HBSC activity was measured as the number of days in the past week on which the respondent accumulated at least 60 minutes of physical activity (0–7 days).

Because these measures differ in wording, recall, and scale, PISA and HBSC estimates were analyzed separately and not directly pooled as if the exposure were identical.

#### Social-integration outcomes
PISA outcomes included:
- school belonging (BELONG weighted-likelihood estimate);
- life satisfaction (0–10 scale);
- school loneliness endorsement based on the relevant school-related item.

HBSC outcomes included:
- life satisfaction;
- classmate support, calculated as the mean of three reversed classmate-support items (higher values indicate greater support);
- frequent loneliness in HBSC 2022, based on the prespecified high-frequency response categories.

PISA BELONG includes loneliness-related content; school belonging and the direct loneliness item are therefore not independent constructs. HBSC classmate support is a proxy for supportive classmate relations and is not identical to PISA school belonging.

#### Group activity context and similarity
For each respondent, we calculated:
- a leave-one-out, final-weight-weighted group mean of activity among other sampled respondents in the same school/cluster;
- the respondent's within-group weighted midrank;
- the leave-one-out weighted proportion of other sampled respondents with exactly the same activity-frequency category.

The exact-match proportion is the primary exposure. A 10-percentage-point increase is the reporting unit. The respondent was excluded from the denominator and numerator. This is a measure of activity-frequency similarity within the sampled group. It is not a measure of actual friendship, interaction, perceived norm, or social influence.

PISA groups are schools. In HBSC, the primary sampling unit can be a class or a school depending on the national survey system; accordingly, we use the more cautious term *school/cluster context* rather than assuming all groups are schools.

### 2.3 Covariates
Models adjusted for the respondent's categorical activity level, age, sex, individual socioeconomic position, group mean socioeconomic position, and group sex composition. PISA socioeconomic position was measured using ESCS; HBSC used the available family-affluence measure. Historical HBSC waves may use a different socioeconomic operationalization from recent waves.

### 2.4 Statistical analysis
Country/system-specific weighted least-squares models were estimated with final student survey weights and cluster-robust variance. The primary M4 specification included individual activity categories, age, sex, individual socioeconomic position, group mean socioeconomic position, group sex composition, group mean activity, within-group midrank, and exact-match proportion.

The exact-match coefficient estimates the conditional association between a 10-percentage-point increase in the share of other sampled students in the same activity category and the social outcome, holding the other modeled terms constant.

Country/system-specific coefficients were synthesized using random-effects restricted maximum likelihood meta-analysis with modified Hartung–Knapp intervals. Equal-system summaries and leave-one-system-out analyses were also retained. These estimates are not population-weighted global averages.

### 2.5 Robustness and multiplicity
The project evaluated alternative group-size thresholds, weighted and unweighted peer aggregates, split-sample peer-context construction using the opposite half of the sampled group, alternative definitions of similarity (including within-one-category similarity and activity distance), and leave-one-system-out estimates.

Holm correction was applied to the prespecified 18-test core family of exact-match associations across the main outcomes and survey waves. A broader 54-test sensitivity family was also examined. Exact-match results were not uniformly significant under the broader sensitivity family; the broader correction is therefore reported rather than concealed.

### 2.6 Survey-design limitations
The analyses use final student weights and cluster-robust variance, but do not fully reconstruct all survey strata and replicate-weight variance procedures for every survey. PISA Fay BRR sensitivity analyses were available for selected models but did not recompute generated peer-context exposures within every replicate. HBSC strata were not available in the harmonized file. Consequently, standard errors should be treated as approximate design-aware estimates rather than exact official complex-survey inference. This limitation must be resolved or explicitly accepted by the target journal before submission.

## 3. Results

### 3.1 Exact activity-frequency similarity and social integration

The primary M4 estimates were directionally consistent across the four waves for life satisfaction.

| Survey wave | Outcome | Systems | N | Random-effects estimate per 10 pp (95% CI) |
|---|---|---:|---:|---:|
| HBSC 2018 | Life satisfaction | 47 | 189,915 | 0.020 (0.010, 0.030) |
| HBSC 2022 | Life satisfaction | 43 | 217,932 | 0.015 (0.005, 0.026) |
| PISA 2022 | Life satisfaction | 71 | 444,906 | 0.022 (0.008, 0.036) |
| PISA 2025 | Life satisfaction | 77 | 472,813 | 0.018 (0.007, 0.029) |

The scale differs across surveys: HBSC life satisfaction and PISA life satisfaction are not assumed to be identical; these estimates are presented as separate replications, not pooled into one common effect.

### 3.2 Belonging and classmate support
For PISA school belonging, the exact-match estimate was 0.013 (95% CI 0.008 to 0.017) in 2022 and 0.009 (0.004 to 0.014) in 2025.

For HBSC classmate support, the estimate was 0.015 (0.010 to 0.020) in 2018 and 0.018 (0.013 to 0.023) in 2022.

These findings suggest a consistent positive association between group activity-frequency similarity and favorable school/classmate social outcomes, although the outcome constructs are not identical across programmes.

### 3.3 Loneliness
For frequent loneliness, the estimates were negative in all three waves where the harmonized measure was available:
- HBSC 2022: -0.005 (95% CI -0.007 to -0.003);
- PISA 2022: -0.004 (-0.006 to -0.002);
- PISA 2025: -0.003 (-0.004 to -0.001).

The magnitude is small. These estimates should not be described as clinically meaningful reductions or causal effects.

### 3.4 Multiplicity
The exact-match estimates survived Holm correction in the prespecified 18-test core family. They did not all survive the broader 54-test sensitivity family. The main text should therefore identify the 18-test family as the prespecified primary family, disclose the broader family results, and avoid describing every sensitivity result as robust.

### 3.5 Other peer-context models
The peer mean and relative-position models are secondary. The peer mean association was not uniformly consistent across PISA and HBSC outcomes. Relative activity position showed more consistent negative associations with favorable support/belonging outcomes in several models, but results varied by outcome and survey. These findings should be reported as secondary exploratory results, not used as the sole basis of the paper's central claim.

The low-activity interaction models (M2) were also mixed across outcomes and waves. They should not be described as demonstrating that low-activity students are harmed by active peers. The interaction coefficient is a difference in the peer-context slope, not evidence of exclusion, stigma, or psychological harm.

## 4. Discussion

### 4.1 Principal findings
Across PISA 2022 and 2025 and HBSC 2018 and 2022, a higher proportion of sampled school/cluster peers reporting the same activity-frequency category as the respondent was associated with higher life satisfaction and more favorable belonging or classmate-support outcomes. Where loneliness was available, the association was small and negative. The pattern persisted after accounting for the respondent's own activity, group mean activity, within-group activity position, and measured individual and group composition.

The central contribution is not the general proposition that physical activity is associated with adolescent well-being. Rather, the study extends an individual-activity perspective by examining a distributional feature of the sampled group: how common it is for students to share an activity-frequency category with other students in their school or sampling cluster.

### 4.2 Theoretical contribution
The findings motivate a contextual account of adolescent activity in which group-level activity distribution may contain information beyond the group's average activity level. Similarity in activity frequency may reflect shared routines, common opportunities, or a more homogeneous activity environment. These mechanisms were not directly measured. We therefore frame them as possible interpretations, not demonstrated explanations.

This perspective also distinguishes group mean activity from activity-frequency similarity. A group can have a similar average activity level but different distributions of activity across students. The exact-match measure captures one aspect of that distribution. It does not capture all forms of similarity, nor does it establish that students interact with one another.

### 4.3 Implications
The results suggest that adolescent physical-activity research may benefit from measuring both individual behavior and the distribution of behavior within school/cluster contexts. For schools, the findings do not justify policies that seek to make students' activity levels more uniform. They instead motivate further longitudinal and network-based research to determine whether shared activity routines, inclusive opportunities, or other contextual characteristics explain the observed associations.

### 4.4 Limitations
First, all analyses are cross-sectional. Reverse causation and selection into schools or classes cannot be excluded. Second, the peer-context groups are sampling clusters, not observed friendship networks. Third, activity measures differ between PISA and HBSC and should not be treated as interchangeable. Fourth, social outcomes also differ: PISA school belonging, HBSC classmate support, and life satisfaction have different item content and scales. Fifth, self-reported activity and social outcomes may contain measurement error. Sixth, the generated group measures are estimated with error, particularly in small clusters. Seventh, final weights and cluster-robust standard errors do not fully reproduce every survey's official stratified and replicate-weight design. Eighth, country/system coverage and outcome-specific missingness vary. Ninth, exact activity-category matching may be influenced by coarse response categories and does not represent perceived similarity. Finally, residual confounding by school climate, resources, health status, and unmeasured social composition remains possible.

### 4.5 Future research
Longitudinal studies with stable class membership and actual friendship-network data are needed to distinguish selection, influence, shared opportunity, and social comparison. Studies should also measure school-level activity opportunities directly rather than infer them from student-reported behavior.

## 5. Conclusion

In four large international survey waves, activity-frequency similarity among sampled school/cluster peers was consistently associated with more favorable adolescent social-integration indicators, conditional on individual activity and group context. The findings support broadening adolescent physical-activity research beyond individual activity volume to include the distribution of activity within school/cluster contexts. They do not establish peer influence or causal effects.

---

## Tables to retain in the submission package

1. Survey and country/system coverage, with exact sampling cluster definition by system.
2. Variable harmonization and coding table, separately for PISA and HBSC.
3. Main M4 country/system-specific estimates and random-effects synthesis.
4. M1–M3 secondary estimates.
5. Sensitivity analyses and Holm correction, including the broader 54-test family.
6. Missingness and group-size/effective-sample-size diagnostics.

## Required checks before journal submission

1. Re-run all scripts from a clean environment and verify every output against the repository.
2. Resolve survey-design inference: restore available strata and recompute PISA BRR replicates with generated peer exposures recalculated within each replicate; document HBSC design variables and any unavailable strata.
3. Verify exact PISA 2025 instrument wording, coding, weights, and public-use file provenance.
4. Confirm the 18-test primary family was defined before inspecting the final M4 results; if not, label Holm results exploratory and avoid calling the family prespecified.
5. Reconcile the broader 54-test family and wave inclusion (including HBSC 2006/2014) with the final main-analysis scope.
6. Complete a systematic literature search and full-text/supplement check before claiming novelty.
7. Confirm data-use permissions, ethics/secondary-analysis requirements, and citation requirements for each dataset.
8. Replace any provisional or inconsistent references with verified APA 7 bibliographic entries.
9. Prepare a transparent data/code availability statement; do not upload individual-level data.
