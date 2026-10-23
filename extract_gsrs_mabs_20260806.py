import json
import csv
from collections import Counter

SOURCE = "gsrs_proteins_20260806.jsonl"
OUTPUT_JSONL = "gsrs_mabs_20260806.jsonl"
OUTPUT_TSV = "gsrs_mabs_20260806_summary.tsv"

TYPES = {
    "MONOCLONAL ANTIBODY",
    "MONOCLONAL ANTIBODY CONJUGATE",
    "BISPECIFIC ANTIBODY",
}

counts = Counter()
rows = []

fields = [
    "name", "unii", "uuid", "protein_type",
    "protein_subtype", "definition_type",
    "n_chains", "n_sequences", "chain_lengths",
    "unique_sequences", "n_unique_sequences",
    "gsrs_url"
]

with open(SOURCE, encoding="utf-8") as infile, \
     open(OUTPUT_JSONL, "w", encoding="utf-8") as outfile:

    for line in infile:
        rec = json.loads(line)
        protein = rec.get("protein") or {}

        ptype = str(protein.get("proteinType") or "").upper()

        if ptype not in TYPES:
            continue

        counts["antibody_records"] += 1
        counts[ptype] += 1

        definition = str(rec.get("definitionType") or "").upper()
        counts["definition_" + definition] += 1

        subunits = protein.get("subunits") or []
        sequences = [
            str(s.get("sequence") or "").upper()
            for s in subunits
            if s.get("sequence")
        ]

        unique_sequences = list(dict.fromkeys(sequences))

        names = rec.get("names") or []
        display_names = [
            n.get("name", "")
            for n in names
            if n.get("displayName")
        ]

        name = (
            display_names[0] if display_names
            else rec.get("_name", "")
        )

        unii = rec.get("approvalID", "")
        uuid = rec.get("uuid", "")

        rows.append({
            "name": name,
            "unii": unii,
            "uuid": uuid,
            "protein_type": ptype,
            "protein_subtype": protein.get("proteinSubType", ""),
            "definition_type": definition,
            "n_chains": len(subunits),
            "n_sequences": len(sequences),
            "chain_lengths": ";".join(map(str, map(len, sequences))),
            "unique_sequences": ";".join(unique_sequences),
            "n_unique_sequences": len(unique_sequences),
            "gsrs_url": (
                "https://precision.fda.gov/ginas/app/ui/substances/" + unii
            )
        })

        outfile.write(json.dumps(rec, ensure_ascii=False) + "\n")

with open(OUTPUT_TSV, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

print("\nGSRS August 2026 antibody extraction")
print("=" * 45)

for key, value in sorted(counts.items()):
    print(f"{key}: {value}")

print("\nRecords with at least 2 unique sequences:",
      sum(r["n_unique_sequences"] >= 2 for r in rows))

print("Records with exactly 2 unique sequences:",
      sum(r["n_unique_sequences"] == 2 for r in rows))

print("\nSaved:", OUTPUT_JSONL)
print("Saved:", OUTPUT_TSV)
