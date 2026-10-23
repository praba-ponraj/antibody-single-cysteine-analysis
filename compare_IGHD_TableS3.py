import csv

s3 = {
    "direct": {
        "IGHD2-2*01", "IGHD2-2*02", "IGHD2-2*03",
        "IGHD2-8*01", "IGHD2-8*02", "IGHD2-15*01",
        "IGHD2-21*01", "IGHD2-21*02",
        "IGHD3-10*02", "IGHD3-16*01",
    },
    "inverted": {
        "IGHD1-1*01", "IGHD2-21*01", "IGHD2-21*02",
        "IGHD3-3*02", "IGHD4-4*01", "IGHD4-11*01",
        "IGHD5-5*01", "IGHD5-18*01", "IGHD5-24*01",
        "IGHD6-6*01", "IGHD6-13*01",
        "IGHD6-19*01", "IGHD6-25*01",
    },
}

with open("D_all_six_frames.tsv", newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

for orientation in ("direct", "inverted"):
    present = {
        r["allele"] for r in rows
        if r["orientation"] == orientation
    }
    positive = [
        r for r in rows
        if r["orientation"] == orientation
        and int(r["cys_count"]) > 0
    ]
    current = {r["allele"] for r in positive}

    print(f"\n{'=' * 72}\n{orientation.upper()}")
    print(f"Table S3A: {len(s3[orientation])} alleles")
    print(f"Current FASTA, all functionality classes: {len(current)} Cys-positive alleles")

    print("\nAllele | Functionality | Frame offset | Cys | Stops | Translation")
    for r in sorted(
        positive, key=lambda x: (x["allele"], int(x["frame_offset_nt"]))
    ):
        print(
            f"{r['allele']} | {r['functionality']} | "
            f"{r['frame_offset_nt']} | {r['cys_count']} | "
            f"{r['stop_count']} | {r['sequence_aa']}"
        )

    print("\nS3A alleles absent from current FASTA:")
    print(", ".join(sorted(s3[orientation] - present)) or "None")

    print("\nS3A alleles present but without Cys in current translations:")
    print(", ".join(sorted((s3[orientation] & present) - current)) or "None")

    print("\nCurrent Cys-positive alleles not listed in S3A:")
    print(", ".join(sorted(current - s3[orientation])) or "None")

    functional = [
        r for r in positive
        if r["functionality"] == "F" and r["partial"] == "NO"
    ]
    for n in sorted({int(r["cys_count"]) for r in functional}):
        subset = [r for r in functional if int(r["cys_count"]) == n]
        print(
            f"\nFunctional, nonpartial; {n} Cys: "
            f"{len(subset)} frames, "
            f"{len({r['allele'] for r in subset})} distinct alleles"
        )
