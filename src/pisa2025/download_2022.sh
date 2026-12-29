#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p data/raw/pisa2022
cd data/raw/pisa2022
curl --fail --retry 3 --location -o STU.zip https://webfs.oecd.org/pisa2022/STU_QQQ_SPSS.zip
unzip -o STU.zip
