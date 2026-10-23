#!/usr/bin/env python3
import csv
import hashlib
from pathlib import Path
from collections import defaultdict

FILES = {
    "IGHV": "hv-imgt-480.fas",
    "IGKV": "kv-imgt-140.fas",
    "IGLV": "lv-imgt-133.fas",
    "IGHJ": "hj-imgt.fas",
    "IGKJ": "kj-imgt.fas",
    "IGLJ": "lj-imgt.fas",
    "IGHD": "IGHD.fas.fasta",
}
OUT = Path("germline_cys_results")
OUT.mkdir(exist_ok=True)


def fasta(path):
    header, sequence = None, []
    with open(path, encoding="utf-8-sig") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence).upper()
                header, sequence = line[1:], []
            elif header is not None:
                sequence.append("".join(line.split()))
        if header is not None:
            yield header, "".join(sequence).upper()


def metadata(header):
    fields = [x.strip() for x in header.split("|")]
    if len(fields) < 5:
        raise ValueError(f"Unexpected FASTA header: {header}")
    allele = fields[1]
    return {
        "accession": fields[0],
        "allele": allele,
        "gene": allele.split("*")[0],
        "functionality": fields[3],
        "region": fields[4],
        "partial": "YES" if "partial" in header.lower() else "NO",
    }


def write_tsv(filename, rows, fields):
    with open(OUT / filename, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def region(position):
    if position <= 26:
        return "FR1"
    if position <= 38:
        return "CDR1"
    if position <= 55:
        return "FR2"
    if position <= 65:
        return "CDR2"
    if position <= 104:
        return "FR3"
    return "CDR3_V_encoded"


v_rows, j_rows, d_rows, checksums = [], [], [], []
seen = {}

# Standard genetic code.
bases = "TCAG"
amino_acids = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)
codons = [a + b + c for a in bases for b in bases for c in bases]
code = dict(zip(codons, amino_acids))


def translate(sequence):
    return "".join(
        code.get(sequence[i:i + 3], "X")
        for i in range(0, len(sequence) - 2, 3)
    )


for group, filename in FILES.items():
    path = Path(filename)
    if not path.exists():
        raise SystemExit(f"Missing input file: {path}")

    checksums.append({
        "file": filename,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    })

    for header, sequence in fasta(path):
        meta = metadata(header)
        key = (group, meta["allele"])
        signature = (sequence, meta["functionality"], meta["partial"])
        if key in seen:
            if seen[key] == signature:
                print(f"Counting identical duplicate once: {meta['allele']}")
                continue
            raise SystemExit(
                f"Conflicting duplicate allele in {filename}: {meta['allele']}"
            )
        seen[key] = signature
        common = {"group": group, **meta, "source_file": filename}

        if group.endswith("V"):
            if any(c not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ.*-" for c in sequence):
                raise SystemExit(f"Unexpected sequence characters: {header}")

            cysteines = [
                i for i, aa in enumerate(sequence, start=1) if aa == "C"
            ]
            canonical = (
                len(sequence) >= 104
                and sequence[22] == "C"
                and sequence[103] == "C"
            )
            extras = [p for p in cysteines if p not in (23, 104)]
            eligible = (
                meta["functionality"] == "F"
                and meta["partial"] == "NO"
                and canonical
                and "*" not in sequence
                and "X" not in sequence
            )

            # IMGT-gapped V sequences map directly through position 104.
            # Beyond 104, retain alignment columns without claiming exact
            # mature CDR3 IMGT numbering or insertion labels.
            sites = [
                f"{p}:{region(p)}"
                if p <= 104
                else f"alignment_column_{p}:CDR3_V_encoded"
                for p in extras
            ]
            v_rows.append({
                **common,
                "canonical_C23_C104": "YES" if canonical else "NO",
                "main_analysis": "YES" if eligible else "NO",
                "total_cys": len(cysteines),
                "additional_cys": len(extras),
                "additional_sites": ";".join(sites),
                "sequence_gapped": sequence,
                "sequence_ungapped": sequence.replace(".", "").replace("-", ""),
            })

        elif group.endswith("J"):
            if "." in sequence or "-" in sequence:
                raise SystemExit(f"Expected ungapped J amino acids: {header}")
            positions = [
                str(i) for i, aa in enumerate(sequence, start=1) if aa == "C"
            ]
            eligible = (
                meta["functionality"] == "F"
                and meta["partial"] == "NO"
                and "*" not in sequence
                and "X" not in sequence
            )
            j_rows.append({
                **common,
                "main_analysis": "YES" if eligible else "NO",
                "cys_count": len(positions),
                "cys_positions_in_J_translation": ";".join(positions),
                "sequence_aa": sequence,
            })

        else:
            if any(c not in "ACGTRYSWKMBDHVN" for c in sequence):
                raise SystemExit(f"Expected IGHD nucleotides: {header}")
            reverse = sequence.translate(
                str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
            )[::-1]
            for orientation, nucleotides in (
                ("direct", sequence), ("inverted", reverse)
            ):
                for offset in range(3):
                    aa = translate(nucleotides[offset:])
                    positions = [
                        str(i) for i, residue in enumerate(aa, start=1)
                        if residue == "C"
                    ]
                    d_rows.append({
                        **common,
                        "orientation": orientation,
                        "frame_offset_nt": offset,
                        "cys_count": len(positions),
                        "cys_positions_in_translation": ";".join(positions),
                        "stop_count": aa.count("*"),
                        "ambiguous_aa_count": aa.count("X"),
                        "sequence_nt_oriented": nucleotides,
                        "sequence_aa": aa,
                    })


base_fields = [
    "group", "accession", "allele", "gene", "functionality",
    "region", "partial", "source_file"
]
v_fields = base_fields + [
    "canonical_C23_C104", "main_analysis", "total_cys",
    "additional_cys", "additional_sites",
    "sequence_gapped", "sequence_ungapped"
]
j_fields = base_fields + [
    "main_analysis", "cys_count", "cys_positions_in_J_translation",
    "sequence_aa"
]
d_fields = base_fields + [
    "orientation", "frame_offset_nt", "cys_count",
    "cys_positions_in_translation", "stop_count", "ambiguous_aa_count",
    "sequence_nt_oriented", "sequence_aa"
]

write_tsv("V_all_alleles.tsv", v_rows, v_fields)
write_tsv(
    "V_single_additional_cys.tsv",
    [r for r in v_rows
     if r["main_analysis"] == "YES" and r["additional_cys"] == 1],
    v_fields,
)
write_tsv("J_all_alleles.tsv", j_rows, j_fields)
write_tsv(
    "J_cys_positive.tsv",
    [r for r in j_rows
     if r["main_analysis"] == "YES" and r["cys_count"] > 0],
    j_fields,
)
write_tsv("D_all_six_frames.tsv", d_rows, d_fields)
write_tsv(
    "D_cys_positive_frames.tsv",
    [r for r in d_rows if r["cys_count"] > 0],
    d_fields,
)
write_tsv("input_checksums.tsv", checksums, ["file", "sha256"])

summary = []
for group in ("IGHV", "IGKV", "IGLV", "IGHJ", "IGKJ", "IGLJ"):
    is_v = group.endswith("V")
    source = v_rows if is_v else j_rows
    all_rows = [r for r in source if r["group"] == group]
    eligible = [r for r in all_rows if r["main_analysis"] == "YES"]
    count_field = "additional_cys" if is_v else "cys_count"
    counts = defaultdict(int)
    for row in eligible:
        counts[row[count_field]] += 1

    for count in sorted(set(counts) | {0, 1, 2}):
        selected = [r for r in eligible if r[count_field] == count]
        summary.append({
            "group": group,
            "input_alleles": len(all_rows),
            "eligible_alleles": len(eligible),
            "eligible_genes": len({r["gene"] for r in eligible}),
            "cys_category": count,
            "alleles_in_category": len(selected),
            "percent_eligible_alleles": (
                f"{100 * len(selected) / len(eligible):.2f}"
                if eligible else ""
            ),
            "genes_with_any_allele_in_category": len({
                r["gene"] for r in selected
            }),
        })

write_tsv("V_J_summary.tsv", summary, [
    "group", "input_alleles", "eligible_alleles", "eligible_genes",
    "cys_category", "alleles_in_category", "percent_eligible_alleles",
    "genes_with_any_allele_in_category"
])

print("\nV genes: complete functional alleles with canonical C23/C104")
for group in ("IGHV", "IGKV", "IGLV"):
    eligible = [
        r for r in v_rows
        if r["group"] == group and r["main_analysis"] == "YES"
    ]
    single = [r for r in eligible if r["additional_cys"] == 1]
    print(f"\n{group}: {len(single)}/{len(eligible)} alleles "
          "have exactly one additional Cys")
    for row in single:
        print(f"  {row['allele']:22s} {row['additional_sites']}")

print("\nJ genes: complete functional alleles")
for group in ("IGHJ", "IGKJ", "IGLJ"):
    eligible = [
        r for r in j_rows
        if r["group"] == group and r["main_analysis"] == "YES"
    ]
    positive = [r for r in eligible if r["cys_count"] > 0]
    print(f"{group}: {len(positive)}/{len(eligible)} contain Cys")
    for row in positive:
        print(f"  {row['allele']}: {row['sequence_aa']}")

print("\nIGHD: functional, nonpartial alleles; stop-free, unambiguous frames")
for orientation in ("direct", "inverted"):
    frames = [
        r for r in d_rows
        if r["functionality"] == "F" and r["partial"] == "NO"
        and r["orientation"] == orientation
        and r["stop_count"] == 0 and r["ambiguous_aa_count"] == 0
    ]
    positive = [r for r in frames if r["cys_count"] > 0]
    print(
        f"{orientation}: {len(positive)} Cys-containing frames; "
        f"{len({r['allele'] for r in positive})} distinct alleles; "
        f"{len({r['gene'] for r in positive})} distinct genes"
    )

print(f"\nTables saved in: {OUT.resolve()}")
print("Gene categories can overlap when alleles of a gene differ.")
print("D-frame results describe coding potential, not observed usage.")
