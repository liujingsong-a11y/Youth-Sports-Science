# GSHS raw-data source inventory for current project

Audit date: 2027-01-02
Repository: Youth-Sports-Science

This inventory maps the 13 surveys already represented in the committed GSHS audit output to their official WHO NCD Microdata Repository records. These are official records, not files downloaded in this execution. The raw `.dta` files are not present in the repository's `data/raw/gshs/` directory or current working container.

| Existing project label | Official survey | WHO catalog ID | Official study record | Geography note |
|---|---|---:|---|---|
| Argentina2018 | Argentina 2018 | 866 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/866 | National plus subnational; select National dataset, not province/site files |
| Bolivia2018 | Bolivia 2018 | 881 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/881 | National dataset plus Highland/Plains/Valley files; use National dataset |
| Brunei2019 | Brunei Darussalam 2019 | 940 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/940 | Verify national coverage and variable availability in metadata |
| Fiji2016 | Fiji 2016 | 656 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/656 | National survey record |
| Panama2018 | Panama 2018 | 879 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/879 | National survey record |
| Philippines2019 | Philippines 2019 | 944 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/944 | National survey record |
| Rodrigues2019 | Mauritius 2019 (Rodrigues) | 975 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/975 | **Subnational: Rodrigues only; exclude from national-country pooled interpretation** |
| SaintLucia2018 | Saint Lucia 2018 | 877 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/877 | National survey record |
| SaintVincentAndTheGrenadines2018 | Saint Vincent and the Grenadines 2018 | 878 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/878 | National survey record |
| SolomonIslands2023 | Solomon Islands 2023 | 992 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/992 | National survey record; newly added 2026 |
| Thailand2021 | Thailand 2021 | 946 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/946 | National dataset, 5,661 cases, 132 variables |
| Uruguay2019 | Uruguay 2019 | 945 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/945 | National dataset plus Montevideo/rest-of-country files; use national dataset |
| WallisFutuna2023 | Wallis and Futuna 2023 | 994 | https://extranet.who.int/ncdsmicrodata/index.php/catalog/994 | National census of grades 5 through CAP2; 919 cases, 208 variables |

## Important data-access findings
- The WHO NCD Microdata Repository catalog currently lists 165 GSHS studies. The WHO catalog marks public-use studies as "Direct data access" where applicable.
- Study pages expose a "Get Microdata" route and terms-of-use gate. The retrieval process requires explicit acceptance of the terms in the site interface. This environment's web retrieval can inspect the public catalog and metadata but cannot submit the site's interactive consent form or transfer the resulting authenticated/session-bound file bytes into the analysis container.
- The project container currently has no GSHS `.dta` files. A direct network request from the execution container to the WHO host also failed due to unavailable DNS/network access. Thus no new microdata download or fresh model run is claimed.
- WHO terms require statistical/scientific use, aggregate reporting, no re-identification, no attempts to link datasets to identify people or organizations, source citation, and sending WHO an electronic copy of resulting publications. Some country metadata additionally state sharing planned publications before publication, offering co-authorship to the survey coordinator, and non-commercial/not-for-profit public-health use. Check the terms attached to each individual study before proceeding.

## Critical correction to project scope
The prior 13-survey pool is not 13 independent national samples: Rodrigues 2019 is explicitly a Rodrigues-only subnational survey. It must not be described as a country-level sample of Mauritius. For country-level cross-national pooling, remove Rodrigues or treat it in a clearly labeled subnational sensitivity analysis. Argentina and Uruguay include national and subnational data files; select their national files only. Bolivia has national and regional data files; select the national file only.

## Confirmed variable availability example
Thailand 2021's WHO data dictionary confirms:
- q49 physical activity in past 7 days;
- q50 walking/cycling to school;
- q51 physical education attendance;
- q22 loneliness;
- q27 close friends;
- q54 other students kind and helpful;
- weight, stratum, PSU;
and a national file with 5,661 cases and 132 variables.
This supports feasibility for the intended four-profile exposure and outcomes in that survey. It does not prove identical coding in every country; each country dictionary and questionnaire must be checked before harmonization.

## Next step
Use the official study pages above, select "Get Microdata", accept the terms in the WHO interface, and retrieve the national dataset files. Place only authorized local copies in `data/raw/gshs/`; never commit individual-level data to GitHub. Then run `src/gshs/four_profile_missingness.R` and audit country-specific coding before interpreting pooled results.
