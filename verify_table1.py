#!/usr/bin/env python3
import csv
import hashlib
from pathlib import Path
from collections import defaultdict

ROOT = Path.cwd().parent
FILES = {
    "IGHV": "hv-imgt-480.fas",
    "IGKV": "kv-imgt-140.fas",
    "IGLV": "lv-imgt-133.fas",
    "IGHJ": "hj-imgt.fas",
    "IGKJ": "kj-imgt.fas",
    "IGLJ": "lj-imgt.fas",
    "IGHD": "IGHD.fas.fasta",
}
errors = []

def read_tsv(name):
    with open(name, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def fasta(path):
    header, sequence = None, []
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence).upper()
                header, sequence = line[1:], []
            elif header is not None and line:
                sequence.append("".join(line.split()))
    if header is not None:
        yield header, "".join(sequence).upper()

def region(p):
    for end, label in (
        (26, "FR1"), (38, "CDR1"), (55, "FR2"),
        (65, "CDR2"), (104, "FR3"),
    ):
        if p <= end:
            return label
    return "CDR3_V_encoded"

# Standard genetic code, specified independently of the analysis script.
code = {}
for aa, codons in {
    "F": "TTT TTC", "L": "TTA TTG CTT CTC CTA CTG",
    "I": "ATT ATC ATA", "M": "ATG",
    "V": "GTT GTC GTA GTG",
    "S": "TCT TCC TCA TCG AGT AGC",
    "P": "CCT CCC CCA CCG", "T": "ACT ACC ACA ACG",
    "A": "GCT GCC GCA GCG", "Y": "TAT TAC",
    "*": "TAA TAG TGA", "H": "CAT CAC",
    "Q": "CAA CAG", "N": "AAT AAC", "K": "AAA AAG",
    "D": "GAT GAC", "E": "GAA GAG",
    "C": "TGT TGC", "W": "TGG",
    "R": "CGT CGC CGA CGG AGA AGG",
    "G": "GGT GGC GGA GGG",
}.items():
    for codon in codons.split():
        code[codon] = aa
assert len(code) == 64

def translate(nt, offset):
    return "".join(
        code.get(nt[i:i+3], "X")
        for i in range(offset, len(nt)-2, 3)
    )

# Check that the source inputs have not changed.
for r in read_tsv("input_checksums.tsv"):
    path = ROOT / r["file"]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != r["sha256"]:
        errors.append(f"Input checksum changed: {path.name}")

eligible = defaultdict(dict)
positive = defaultdict(dict)
sites = defaultdict(set)
duplicate_count = 0

def register(group, allele, gene, locations):
    eligible[group][allele] = gene
    if locations:
        positive[group][allele] = gene
        for location in locations:
            sites[(group, location)].add(allele)

for group, filename in FILES.items():
    seen = {}
    for header, seq in fasta(ROOT / filename):
        fields = [x.strip() for x in header.split("|")]
        allele, status = fields[1], fields[3]
        gene = allele.split("*")[0]
        partial = "partial" in header.lower()
        signature = (seq, status, partial)

        if allele in seen:
            if seen[allele] != signature:
                errors.append(f"Conflicting duplicate: {group} {allele}")
            else:
                duplicate_count += 1
            continue
        seen[allele] = signature

        if status != "F" or partial:
            continue

        if group.endswith("V"):
            if (
                len(seq) < 104
                or seq[22] != "C"
                or seq[103] != "C"
                or "*" in seq or "X" in seq
            ):
                continue
            extra = [
                p for p, aa in enumerate(seq, 1)
                if aa == "C" and p not in (23, 104)
            ]
            loc = []
            if len(extra) == 1:
                p = extra[0]
                loc = [
                    f"{p}:{region(p)}" if p <= 104 else
                    f"alignment_column_{p}:CDR3_V_encoded"
                ]
            register(group, allele, gene, loc)

        elif group.endswith("J"):
            if "*" in seq or "X" in seq:
                continue
            if "." in seq or "-" in seq:
                errors.append(f"Unexpected J alignment gaps: {allele}")
                continue
            loc = (
                [f"J-segment aa {seq.index('C') + 1}"]
                if seq.count("C") == 1 else []
            )
            register(group, allele, gene, loc)

        else:
            rev = seq.translate(str.maketrans(
                "ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"
            ))[::-1]
            for orientation, nt in (("direct", seq), ("inverted", rev)):
                label = f"IGHD {orientation}"
                loc = []
                for offset in range(3):
                    aa = translate(nt, offset)
                    # Retain stop-containing frames, matching Table 1.
                    if aa.count("C") == 1 and "X" not in aa:
                        loc.append(
                            f"offset {offset}: D-segment aa "
                            f"{aa.index('C') + 1}"
                        )
                register(label, allele, gene, loc)

columns = [
    "eligible_functional_genes",
    "eligible_functional_alleles",
    "genes_with_single_cys",
    "alleles_with_single_cys",
    "percent_eligible_alleles",
]
order = [
    "IGHV", "IGHD direct", "IGHD inverted", "IGHJ",
    "IGKV", "IGKJ", "IGLV", "IGLJ",
]
saved_rows = read_tsv("Table1_germline_summary.tsv")
saved = {r["gene_segment"]: r for r in saved_rows}
if len(saved_rows) != len(order) or set(saved) != set(order):
    errors.append("Unexpected or duplicate Table 1 segment rows")

print("\nINDEPENDENT FASTA RECOUNT")
print("Segment\tGenes\tAlleles\tCys genes\tCys alleles\t%")

for group in order:
    total = len(eligible[group])
    count = len(positive[group])
    values = [
        str(len(set(eligible[group].values()))),
        str(total),
        str(len(set(positive[group].values()))),
        str(count),
        f"{100 * count / total:.2f}" if total else "",
    ]
    print(group + "\t" + "\t".join(values))
    for column, value in zip(columns, values):
        actual = saved.get(group, {}).get(column)
        if actual != value:
            errors.append(
                f"{group}, {column}: saved={actual}, recount={value}"
            )

# Compare every location and its exact allele membership.
saved_sites = {}
for r in read_tsv("TableS_germline_single_cys_locations.tsv"):
    key = (r["gene_segment"], r["location"])
    members = set(filter(None, r["alleles"].split(";")))
    if key in saved_sites:
        errors.append(f"Duplicate supplementary location: {key}")
    saved_sites[key] = members
    if int(r["single_cys_alleles_at_location"]) != len(members):
        errors.append(f"Wrong supplementary location count: {key}")

for key in set(sites) | set(saved_sites):
    if sites.get(key, set()) != saved_sites.get(key, set()):
        errors.append(f"Supplementary allele/location mismatch: {key}")

print(f"\nIdentical duplicate records counted once: {duplicate_count}")

if errors:
    print("\nCHECK FAILED")
    for error in errors:
        print(" -", error)
    raise SystemExit(1)

print("\nPASS: input checksums match.")
print("PASS: Table 1 counts and percentages match the original FASTAs.")
print("PASS: supplementary positions and allele memberships match.")
print("\nTable 1 is verified under the stated eligibility and frame rules.")
