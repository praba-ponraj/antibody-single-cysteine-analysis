import csv
import json
from anarci import anarci

# Name, UNII, domain carrying the single additional Cys, IMGT position
TARGETS = [
    ("Falbikitug", "E4JL3K3CI6", "VH", "106"),
    ("Figitumumab", "VE267FC2UB", "VL", "116"),
    ("Grisnilimab", "5ADI68Z0PC", "VL", "108"),
    ("Gulgafafusp_alfa", "LYK65H95KT", "VL", "103"),
    ("Iodine_I131_mAb_81C6", "D4E1UP3RMV", "VH", "74"),
    ("Laprituximab", "4CK8OPD3FG", "VH", "52"),
    ("Muromonab_CD3", "JGA39ICE2V", "VH", "114"),
    ("Ordesekimab", "EJ48MR05C3", "VH", "114"),
    ("Ormutivimab", "N7NY3SG25X", "VL", "105"),
    ("Pamrevlumab", "QS5F6VTS0O", "VH", "117"),
    ("Pidilizumab", "B932PAQ1BQ", "VL", "88"),
    ("Rafivirumab", "F6G4126BPE", "VL", "105"),
    ("Secukinumab", "DLG4EML025", "VL", "116"),
    ("Seribantumab", "1N3L70MDFX", "VL", "105"),
    ("Teplizumab", "S4M959U2IJ", "VH", "114"),
    ("Tositumomab", "0343IGH41U", "VH", "88"),
    ("Tositumomab_I131", "K1KT5M40JC", "VH", "88"),
    ("Tregalizumab", "43D26MK176", "VH", "37"),
    ("Urelumab", "230902QLLC", "VL", "119"),
    ("Sotigalimab", "JEA93WJ5DG", "VL", "106"),
    ("Firsekibart", "6ZU8B6H4KT", "VL", "40"),
    ("Solitomab", "ZQQ51B5708", "VH", "114"),
    ("Palivizumab", "DQ448MW7KS", "VL", "25"),
]

# Palivizumab VL from the 2HWZ sequence you supplied.
PALIVIZUMAB_VL = (
    "DIQMTQSPSTLSASVGDRVTITCKCQLSVGYMHWYQQKPGKAPKLLIY"
    "DTSKLASGVPSRFSGSGSGTAFTLTISSLQPDDFATYYCFQGSGYPFT"
    "FGGGTKLEIK"
)

source_file = "gsrs_mabs_20260806.jsonl"
wanted = {unii for _, unii, _, _ in TARGETS}
records = {}

with open(source_file, encoding="utf-8-sig") as handle:
    for line_number, line in enumerate(handle, 1):
        if not line.strip():
            continue
        try:
            record = json.loads(line)
        except json.JSONDecodeError as error:
            raise SystemExit(f"JSON error at line {line_number}: {error}")

        unii = record.get("approvalID")
        if unii not in wanted:
            continue
        if record.get("definitionType", "PRIMARY") != "PRIMARY":
            continue
        if unii in records:
            raise SystemExit(f"Multiple PRIMARY records for {unii}")
        records[unii] = record

entries = []
report = []

for name, unii, expected_domain, expected_position in TARGETS:
    record = records.get(unii, {})
    source = source_file
    sequences = []

    for subunit in (record.get("protein") or {}).get("subunits", []):
        sequence = "".join(subunit.get("sequence", "").split()).upper()
        if sequence and sequence not in sequences:
            sequences.append(sequence)

    if unii == "DQ448MW7KS" and not sequences:
        sequences = [PALIVIZUMAB_VL]
        source = "PDB_2HWZ_user_supplied_sequence"

    matches = []
    status = "NO_SOURCE_SEQUENCE"

    if sequences:
        try:
            numbering, details, _ = anarci(
                [(f"{name}_{i}", seq) for i, seq in enumerate(sequences)],
                scheme="imgt",
                output=False,
            )

            status = "NO_MATCHING_SINGLE_CYS_DOMAIN"

            for i, domains in enumerate(numbering):
                for j, domain in enumerate(domains or []):
                    chain_type = details[i][j].get("chain_type")
                    domain_type = (
                        "VH" if chain_type == "H"
                        else "VL" if chain_type in ("K", "L")
                        else None
                    )
                    if domain_type != expected_domain:
                        continue

                    residues, start, end = domain
                    positions = {
                        f"{number}{insertion.strip()}": aa
                        for (number, insertion), aa in residues
                        if aa != "-"
                    }

                    # Require both canonical cysteines.
                    if positions.get("23") != "C" or positions.get("104") != "C":
                        continue

                    extras = [
                        position for position, aa in positions.items()
                        if aa == "C" and position not in ("23", "104")
                    ]

                    # Select only a domain with exactly one additional Cys,
                    # at the position specified in Table 1.
                    if extras != [expected_position]:
                        continue

                    sequence = "".join(
                        aa for _, aa in residues if aa != "-"
                    )
                    if sequence not in matches:
                        matches.append(sequence)

            if len(matches) == 1:
                status = "OK"
                sequence = matches[0]
                header = (
                    f"{name}|UNII={unii}|{expected_domain}"
                    f"|extra_Cys_IMGT={expected_position}|source={source}"
                )
                entries.append((header, sequence))
            elif len(matches) > 1:
                status = "MULTIPLE_MATCHES_REVIEW"

        except Exception as error:
            status = f"ERROR: {error}"

    report.append([
        name, unii, expected_domain, expected_position,
        len(matches[0]) if status == "OK" else "",
        source, status,
    ])
    print(f"{name:28s} {expected_domain}{expected_position:4s} {status}")

with open("table23_single_cys_domains.fasta", "w") as handle:
    for header, sequence in entries:
        handle.write(f">{header}\n")
        for offset in range(0, len(sequence), 80):
            handle.write(sequence[offset:offset + 80] + "\n")

with open("table23_single_cys_domains.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "antibody", "unii", "domain", "extra_cys_imgt",
        "domain_length", "source", "status",
    ])
    writer.writerows(report)

print(f"\nExtracted: {len(entries)}/{len(TARGETS)} records")
print("FASTA: table23_single_cys_domains.fasta")
print("Report: table23_single_cys_domains.tsv")
