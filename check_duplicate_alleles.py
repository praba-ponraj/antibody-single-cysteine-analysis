from collections import defaultdict

records = defaultdict(list)
header, parts = None, []

def save():
    if header is not None:
        allele = header.split("|")[1]
        records[allele].append((header, "".join(parts).upper()))

with open("lv-imgt-133.fas") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            save()
            header, parts = line[1:], []
        elif header is not None:
            parts.append("".join(line.split()))
    save()

for allele, entries in records.items():
    if len(entries) > 1:
        print(f"\n{allele}: {len(entries)} records")
        print("Distinct sequences:", len({s for _, s in entries}))
        for h, s in entries:
            print(f">{h}\n{s}")
