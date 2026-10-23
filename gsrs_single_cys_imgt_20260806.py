import csv
from collections import Counter
from anarci import anarci

INPUT = "gsrs_mabs_20260806_summary.tsv"
OUTPUT = "gsrs_single_cys_imgt_20260806.tsv"
CANDIDATES = "gsrs_single_cys_candidates_20260806.tsv"
QC = "gsrs_single_cys_qc_20260806.tsv"

CANONICAL = {23, 104}

def region(pos):
    if 27 <= pos <= 38:
        return "CDR1"
    if 56 <= pos <= 65:
        return "CDR2"
    if 105 <= pos <= 117:
        return "CDR3"
    return "FR"

def analyze_chain(seq, label):
    numbered, alignments, _ = anarci(
        [(label, seq)],
        scheme="imgt"
    )

    if not numbered[0] or not alignments[0]:
        return None, "NO_DOMAIN"

    if len(numbered[0]) != 1:
        return None, "MULTIPLE_DOMAINS"

    domain = numbered[0][0]
    chain_type = alignments[0][0]["chain_type"]

    if chain_type not in {"H", "K", "L"}:
        return None, "UNKNOWN_CHAIN_TYPE"

    residues = domain[0]
    positions = {
        (num[0], num[1]): aa
        for num, aa in residues
        if aa != "-"
    }

    canonical_ok = all(
        positions.get((p, " ")) == "C"
        for p in CANONICAL
    )

    extras = []
    for (pos, insertion), aa in positions.items():
        if aa != "C":
            continue
        if pos in CANONICAL and insertion == " ":
            continue

        position_label = str(pos) + insertion.strip()
        extras.append(
            f"{position_label}:{region(pos)}"
        )

    result = {
        "type": chain_type,
        "length": len(seq),
        "domain_start": domain[1],
        "domain_end": domain[2],
        "canonical_ok": canonical_ok,
        "extra_count": len(extras),
        "extra_positions": ";".join(extras),
    }

    return result, "OK" if canonical_ok else "MISSING_CANONICAL_CYS"


with open(INPUT, newline="", encoding="utf-8") as f:
    source = list(csv.DictReader(f, delimiter="\t"))

selected = [
    r for r in source
    if r["definition_type"] == "PRIMARY"
    and r["protein_type"] == "MONOCLONAL ANTIBODY"
    and int(r["n_unique_sequences"]) == 2
]

results = []
qc_rows = []
counts = Counter()

for i, row in enumerate(selected, 1):
    seqs = row["unique_sequences"].split(";")

    chain_results = []
    issues = []

    for j, seq in enumerate(seqs, 1):
        try:
            result, status = analyze_chain(
                seq,
                f"{row['unii']}_chain{j}"
            )
        except Exception as e:
            result = None
            status = "ERROR:" + str(e)

        chain_results.append(result)

        if status != "OK":
            issues.append(f"chain{j}:{status}")

    valid = (
        not issues
        and all(x is not None for x in chain_results)
        and sum(x["type"] == "H" for x in chain_results) == 1
        and sum(x["type"] in {"K", "L"} for x in chain_results) == 1
    )

    if not valid and not issues:
        issues.append("INVALID_VH_VL_PAIR")

    heavy = next(
        (x for x in chain_results if x and x["type"] == "H"),
        None
    )
    light = next(
        (x for x in chain_results if x and x["type"] in {"K", "L"}),
        None
    )

    extra_h = heavy["extra_count"] if heavy else ""
    extra_l = light["extra_count"] if light else ""

    total = (
        extra_h + extra_l
        if valid
        else ""
    )

    output_row = {
        "name": row["name"],
        "unii": row["unii"],
        "uuid": row["uuid"],
        "valid_pair": "YES" if valid else "NO",
        "vh_extra_cys": extra_h,
        "vl_extra_cys": extra_l,
        "total_extra_cys": total,
        "vh_extra_positions": heavy["extra_positions"] if heavy else "",
        "vl_extra_positions": light["extra_positions"] if light else "",
        "light_chain_type": light["type"] if light else "",
        "qc_notes": ";".join(issues),
        "gsrs_url": row["gsrs_url"],
    }

    results.append(output_row)

    if valid:
        counts["valid_pairs"] += 1
        counts[f"extra_{total}"] += 1
    else:
        counts["excluded"] += 1
        qc_rows.append(output_row)

    if i % 100 == 0:
        print(f"Processed {i}/{len(selected)}", flush=True)

fields = list(results[0].keys())

def write_tsv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

write_tsv(OUTPUT, results)

single_cys = [
    r for r in results
    if r["valid_pair"] == "YES"
    and r["total_extra_cys"] == 1
]

write_tsv(CANDIDATES, single_cys)
write_tsv(QC, qc_rows)

print("\nGSRS AUGUST 2026 SINGLE-CYSTEINE ANALYSIS")
print("=" * 50)
print("Candidate records:", len(selected))
print("Validated VH/VL pairs:", counts["valid_pairs"])
print("Excluded records:", counts["excluded"])

print("\nAdditional variable-domain cysteines:")
for key in sorted(k for k in counts if k.startswith("extra_")):
    print(key, counts[key])

print("\nExactly one additional cysteine:", len(single_cys))

if counts["valid_pairs"]:
    prevalence = 100 * len(single_cys) / counts["valid_pairs"]
    print(f"Prevalence: {prevalence:.2f}%")

print("\nSaved:")
print(OUTPUT)
print(CANDIDATES)
print(QC)
