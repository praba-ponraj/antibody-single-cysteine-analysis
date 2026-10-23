import csv
from collections import defaultdict

def read(filename):
    with open(filename, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

v = read("V_all_alleles.tsv")
j = read("J_all_alleles.tsv")
d = read("D_all_six_frames.tsv")

summary = []
locations = []

def add_summary(label, eligible, positive, site_function):
    genes = {r["gene"] for r in eligible}
    alleles = {r["allele"] for r in eligible}
    positive_genes = {r["gene"] for r in positive}
    positive_alleles = {r["allele"] for r in positive}

    sites = defaultdict(set)
    for r in positive:
        for site in site_function(r):
            sites[site].add(r["allele"])

    for site, site_alleles in sorted(sites.items()):
        locations.append({
            "gene_segment": label,
            "location": site,
            "single_cys_alleles_at_location": len(site_alleles),
            "alleles": ";".join(sorted(site_alleles)),
        })

    summary.append({
        "gene_segment": label,
        "eligible_functional_genes": len(genes),
        "eligible_functional_alleles": len(alleles),
        "genes_with_single_cys": len(positive_genes),
        "alleles_with_single_cys": len(positive_alleles),
        "percent_eligible_alleles": (
            f"{100 * len(positive_alleles) / len(alleles):.2f}"
            if alleles else ""
        ),
        "cys_positions_and_regions": "; ".join(sorted(sites)) or "None",
    })

def v_sites(r):
    return r["additional_sites"].split(";")

def j_sites(r):
    return [
        "J-segment aa " + p
        for p in r["cys_positions_in_J_translation"].split(";") if p
    ]

def d_sites(r):
    return [
        f"offset {r['frame_offset_nt']}: D-segment aa {p}"
        for p in r["cys_positions_in_translation"].split(";") if p
    ]

for group in ("IGHV", "IGHD direct", "IGHD inverted",
              "IGHJ", "IGKV", "IGKJ", "IGLV", "IGLJ"):
    if group.startswith("IGHD"):
        orientation = group.split()[1]
        eligible = [
            r for r in d
            if r["functionality"] == "F"
            and r["partial"] == "NO"
            and r["orientation"] == orientation
        ]
        positive = [
            r for r in eligible
            if r["cys_count"] == "1"
            and r["ambiguous_aa_count"] == "0"
        ]
        add_summary(group, eligible, positive, d_sites)

    elif group.endswith("V"):
        eligible = [
            r for r in v
            if r["group"] == group and r["main_analysis"] == "YES"
        ]
        positive = [
            r for r in eligible if r["additional_cys"] == "1"
        ]
        add_summary(group, eligible, positive, v_sites)

    else:
        eligible = [
            r for r in j
            if r["group"] == group and r["main_analysis"] == "YES"
        ]
        positive = [
            r for r in eligible if r["cys_count"] == "1"
        ]
        add_summary(group, eligible, positive, j_sites)

for filename, rows in (
    ("Table1_germline_summary.tsv", summary),
    ("TableS_germline_single_cys_locations.tsv", locations),
):
    with open(filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)
    print("Saved:", filename)

print("\nSegment\tGenes analyzed\tAlleles analyzed\t"
      "Single-Cys genes\tSingle-Cys alleles\t%")
for r in summary:
    print("\t".join(str(r[k]) for k in (
        "gene_segment",
        "eligible_functional_genes",
        "eligible_functional_alleles",
        "genes_with_single_cys",
        "alleles_with_single_cys",
        "percent_eligible_alleles",
    )))
