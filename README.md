# Youth-Sports-Science

Independent survey analyses. No participant records are published.
## National YRBS download verified 2026-12-29

All four national ASCII files and their eight SAS input and format files were downloaded from CDC. See [counts](metadata/yrbs_counts.csv) and [source links and SHA-256 hashes](metadata/yrbs_inventory.csv). The older logs describe an earlier failed attempt.

Run `python3 scripts/audit_yrbs.py --download` with Python 3.9+ and curl. This downloads missing inputs and validates record widths, design fields and the two questionnaire items against CDC recodes. Compare hashes with the committed inventory. The 58,115 paired responses among 61,722 records are unweighted counts before age, team or covariate restrictions. No participant files are committed. GSHS and HBSC remain pending.

## Legacy intake

Python 3.9+, pandas, numpy, curl and pyreadstat for SAV.
Run `python3 pipeline.py download` for national YRBS ASCII and SAS inputs.
Source https://www.cdc.gov/yrbs/data/national-yrbs-datasets-documentation.html
For GSHS and HBSC see metadata/access.csv. Local surveys such as Jaipur,
Sekondi-Takoradi and St Catherine Parish were excluded from national candidates.
Check sampling coverage and item availability before use.

## Analysis

Keep every dataset and mapping under data/raw. Run
`python3 pipeline.py data/raw/example.sav` to generate example.columns.txt.
Without example.json execution then stops. Supply a reviewed mapping in
example.json and repeat. Example only for a hypothetical 1–8 scale:

```json
{"active_days":{"column":"q","codes":{"1":0,"2":1,"3":2,"4":3,"5":4,"6":5,"7":6,"8":7,"9":null}},"weight":{"column":"weight"}}
```

Check each cycle's codebook including implied decimals and missing codes.
The legacy pipeline.py SAS reader does not support the CDC @position layouts. Use the audit script above for these files. Metadata is conceptual,
not validated item-level coding. Run separately by country and year.
Complete cases only. Weighted point estimates only, no design-based inference.
Do not treat independent surveys as repeated observations of the same individuals.
