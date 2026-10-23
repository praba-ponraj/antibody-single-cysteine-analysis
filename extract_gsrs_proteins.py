import gzip
import json
from collections import Counter

source = "dump-public-2026-08-06.gsrs"
output = "gsrs_proteins_20260806.jsonl"

counts = Counter()

with gzip.open(source, "rt", encoding="utf-8") as infile, \
     open(output, "w", encoding="utf-8") as outfile:

    for line in infile:
        line = line.strip()
        if not line:
            continue

        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            counts["invalid_json"] += 1
            continue

        counts["total_records"] += 1

        if str(record.get("substanceClass", "")).lower() != "protein":
            continue

        counts["protein_records"] += 1
        outfile.write(json.dumps(record, ensure_ascii=False) + "\n")

print("Total GSRS records:", counts["total_records"])
print("Protein records:", counts["protein_records"])
print("Invalid JSON records:", counts["invalid_json"])
print("Saved:", output)
