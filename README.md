# Youth-Sports-Science

Independent survey analyses. No participant records are published.
This is a provisional scaffold. Original intake ZIP unavailable locally.
No real data analyzed. See logs/download.jsonl for CDC attempts (UTC).
The initial ZIP transfer also failed (curl 7). WHO access requires terms
and HBSC microdata requires a request. No applications submitted.

## Intake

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
The SAS reader supports simple column ranges only. Metadata is conceptual,
not validated item-level coding. Run separately by country and year.
Complete cases only. Weighted point estimates only, no design-based inference.
Do not treat independent surveys as repeated observations of the same individuals.
