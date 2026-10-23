import csv

output = []

def read(filename):
    with open(filename, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

for r in read("V_all_alleles.tsv"):
    if r["main_analysis"] == "YES" and r["additional_cys"] == "1":
        output.append({
            "group": r["group"],
            "gene": r["gene"],
            "allele": r["allele"],
            "accession": r["accession"],
            "functionality": r["functionality"],
            "orientation": "",
            "frame_offset_nt": "",
            "cys_location": r["additional_sites"],
            "stop_codons_in_frame": "",
        })

for r in read("J_all_alleles.tsv"):
    if r["main_analysis"] == "YES" and r["cys_count"] == "1":
        output.append({
            "group": r["group"],
            "gene": r["gene"],
            "allele": r["allele"],
            "accession": r["accession"],
            "functionality": r["functionality"],
            "orientation": "",
            "frame_offset_nt": "",
            "cys_location": "J_translation_position_" +
                            r["cys_positions_in_J_translation"],
            "stop_codons_in_frame": "",
        })

for r in read("D_all_six_frames.tsv"):
    if (
        r["functionality"] == "F"
        and r["partial"] == "NO"
        and r["cys_count"] == "1"
        and r["ambiguous_aa_count"] == "0"
    ):
        output.append({
            "group": r["group"],
            "gene": r["gene"],
            "allele": r["allele"],
            "accession": r["accession"],
            "functionality": r["functionality"],
            "orientation": r["orientation"],
            "frame_offset_nt": r["frame_offset_nt"],
            "cys_location": "D_translation_position_" +
                            r["cys_positions_in_translation"],
            "stop_codons_in_frame": r["stop_count"],
        })

fields = [
    "group", "gene", "allele", "accession", "functionality",
    "orientation", "frame_offset_nt", "cys_location",
    "stop_codons_in_frame",
]
output.sort(key=lambda r: (
    r["group"], r["allele"], r["orientation"], r["frame_offset_nt"]
))

filename = "germline_single_cys_table.tsv"
with open(filename, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(output)

print("Saved:", filename)
for group in ("IGHV", "IGKV", "IGLV", "IGHJ", "IGKJ", "IGLJ", "IGHD"):
    subset = [r for r in output if r["group"] == group]
    print(
        f"{group}: {len(subset)} rows; "
        f"{len({r['allele'] for r in subset})} distinct alleles"
    )
