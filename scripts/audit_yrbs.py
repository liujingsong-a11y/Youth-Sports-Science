"""Run python3 scripts/audit_yrbs.py [--download] from a checkout. No respondent exports."""
import csv
import hashlib
import math
import re
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
raw = root / "data/raw"
raw.mkdir(parents=True, exist_ok=True)
summary, files = [], []
for year, n, width, pa, sad, team in [
    (2019, 13677, 419, 78, 25, 82),
    (2021, 17232, 421, 77, 25, 80),
    (2023, 20103, 421, 76, 26, 78),
    (2025, 10710, 427, 73, 26, 75),
]:
    parts = []
    for name in [f"XXH{year}_YRBS_Data.dat", f"{year}XXH-SAS-Input-Program.sas",
                 f"{year}XXH-Formats-Program.sas"]:
        url = f"https://www.cdc.gov/yrbs/files/{year}/{name}"
        p = raw / name
        if not p.exists():
            p = raw / "yrbs" / str(year) / name
        if not p.exists() and "--download" in sys.argv:
            p = raw / name
            tmp = p.with_suffix(p.suffix + ".part")
            subprocess.run(["curl", "-fsSL", "--proto", "=https", "--retry", "3",
                            "--max-time", "180", url, "-o", str(tmp)], check=True)
            if not tmp.stat().st_size or tmp.read_bytes().lstrip().startswith(b"<"):
                raise ValueError(name)
            tmp.replace(p)
        b = p.read_bytes()
        files.append([year, name, len(b), hashlib.sha256(b).hexdigest(), url])
        parts.append(b.decode("latin1"))
    data, sas, formats = parts
    rows = data.splitlines()
    if len(rows) != n or {len(x) for x in rows} != {width}:
        raise ValueError(f"Review {year} release length")
    fields = {key.upper(): slice(int(pos)-1, int(pos)-1+int(size))
              for pos, key, size in re.findall(r"@(\d+)\s+(\w+)\s+\$?(\d+)\.", sas)}
    for item, labels in [(pa, ["0 days", "7 days"]), (sad, ["Yes", "No"])]:
        block = formats.split(f"$H{item}S", 1)[1].split(";")[0]
        if any(f'"{i}"="{label}"' not in block for i, label in zip((1,8 if item==pa else 2),labels)):
            raise ValueError(f"Check Q{item} formats")
    complete = 0
    for row in rows:
        def get(key):
            return row[fields[key]].strip()
        a, s = get(f"Q{pa}"), get(f"Q{sad}")
        w = float(get("WEIGHT"))
        if not (math.isfinite(w) and w > 0 and get("STRATUM") and get("PSU")):
            raise ValueError("Invalid design")
        if a and (a not in '12345678' or get("QNPA7DAY") != ('1' if a=='8' else '2')):
            raise ValueError("Activity mismatch")
        if s and (s not in '12' or s != get(f"QN{sad}")):
            raise ValueError("Sadness mismatch")
        complete += bool(a and s)
    summary.append([year, n, width, f"Q{pa}", f"Q{sad}", f"Q{team}", complete])
for name, header, values in [
    ("yrbs_inventory", "year,file,bytes,sha256,url", files),
    ("yrbs_counts", "year,records,width,activity,sadness,teams,activity_and_sadness_nonmissing", summary),
]:
    with (root / "metadata" / (name+".csv")).open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([header.split(","), *values])
print(summary)
