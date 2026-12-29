# Data-source audit — 2026-12-29

## Repository state
The GitHub repository exists at https://github.com/liujingsong-a11y/Youth-Sports-Science (public, default branch `main`). It already contains a provisional `pipeline.py`, `metadata/access.csv`, and a download log.

## YRBS — verified public national microdata
CDC's national data page lists national ASCII and Access datasets, SAS input/format programs, and user guides for 2019, 2021, 2023, and 2025. The exact direct-link targets are recorded in `metadata/yrbs_official_links.csv`.

Official landing page:
https://www.cdc.gov/yrbs/data/national-yrbs-datasets-documentation.html

CDC states national YRBS datasets are free to download and do not require permission. The files are available in ASCII and Access formats, with SAS/SPSS programs to convert ASCII. Each year has its own format library and should be processed separately before harmonization.

## Previous local download attempt
The repository's existing `logs/download.jsonl` records eight failed curl attempts with exit code 7 on 2026-12-28. This indicates the execution environment could not establish the network connection; it is not evidence that the CDC files are unavailable. No YRBS raw data are currently confirmed downloaded in this repository.

## GSHS
WHO NCD Microdata catalogue:
https://extranet.who.int/ncdsmicrodata/index.php/catalog/GSHS

Access is record-specific. Screen each national survey for individual-level microdata, direct access/terms, sample coverage, physical activity items, mental-health items, weights, strata, and PSU. Do not treat all catalogue entries as equivalent national samples. Do not upload restricted respondent-level files to GitHub.

## HBSC
HBSC open-access portal:
https://www.uib.no/en/research/research-infrastructure/hbsc-data-management-centre/open-access

2021/22 international microdata access is via the HBSC portal and applicable data terms. Older rounds may be available through the same open-access programme. Keep approved microdata local unless redistribution is explicitly permitted.

## Analysis rule
This project uses independent replication, not respondent-level pooling across YRBS, GSHS, and HBSC. Analyze each survey/country with its own design variables and weights. Synthesize country-specific effect estimates only when exposure, outcome, recall period, age range, and variance estimation are sufficiently comparable.

## Sources
- CDC national datasets: https://www.cdc.gov/yrbs/data/national-yrbs-datasets-documentation.html
- CDC YRBS FAQ: https://www.cdc.gov/yrbs/faq/
- WHO GSHS catalogue: https://extranet.who.int/ncdsmicrodata/index.php/catalog/GSHS
- HBSC open access: https://www.uib.no/en/research/research-infrastructure/hbsc-data-management-centre/open-access
