#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p data/raw/pisa2025
cd data/raw/pisa2025
for kind in STU SCH; do
  curl --fail --retry 3 --location -o "$kind.zip" "https://webfs.oecd.org/pisa2022/2025/CY09_MS_${kind}_PUF.zip"
  unzip -o "$kind.zip"
done
