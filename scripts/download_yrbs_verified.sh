#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/data/raw/yrbs"
mkdir -p "$OUT" "$ROOT/logs"
YEARS=(2019 2021 2023 2025)
for YEAR in "${YEARS[@]}"; do
  mkdir -p "$OUT/$YEAR"
  for FILE in "XXH${YEAR}_YRBS_Data.dat" "${YEAR}XXH-SAS-Input-Program.sas"; do
    URL="https://www.cdc.gov/yrbs/files/$YEAR/$FILE"
    DEST="$OUT/$YEAR/$FILE"
    TMP="$DEST.part"
    echo "Downloading $YEAR $FILE"
    if curl --fail --location --retry 5 --retry-all-errors --retry-delay 3 --connect-timeout 30 --max-time 600 "$URL" -o "$TMP"; then
      if [ ! -s "$TMP" ]; then
        echo "ERROR: empty download: $URL" >&2
        rm -f "$TMP"
        exit 1
      fi
      mv "$TMP" "$DEST"
      shasum -a 256 "$DEST" >> "$ROOT/logs/yrbs_sha256.txt"
      echo "OK: $DEST"
    else
      echo "FAILED: $URL" | tee -a "$ROOT/logs/yrbs_download_failures.txt"
      rm -f "$TMP"
      exit 1
    fi
  done
done
echo "All selected YRBS files downloaded. Check hashes in logs/yrbs_sha256.txt."
