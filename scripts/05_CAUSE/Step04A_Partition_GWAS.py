
import csv
import gzip
from pathlib import Path
from collections import Counter
from contextlib import ExitStack

root = Path.cwd()

out_dir = (
    root / "04_Harmonization/Chromosome_Data"
)

datasets = {
    "FT3": root.parent / (
        "MVMR/01_exposure_QC/"
        "cleaned_GWAS/FT3_QC.tsv.gz"
    ),
    "Hb": root / "02_Cleaned_GWAS/Hb_QC.tsv.gz",
    "Hct": root / "02_Cleaned_GWAS/Hct_QC.tsv.gz",
    "RBC": root / "02_Cleaned_GWAS/RBC_QC.tsv.gz"
}

columns = [
    "SNP", "CHR", "BP",
    "A1", "A2",
    "BETA", "SE", "P",
    "EAF", "MAF", "N"
]

ft3_columns = [
    "rsid", "chr", "pos",
    "Allele1", "Allele2",
    "Effect", "StdErr", "P.value",
    "Freq1", "MAF", "N"
]

expected = {
    "FT3": 7698906,
    "Hb": 8674093,
    "Hct": 8674863,
    "RBC": 8674351
}

summary = []

for trait, source in datasets.items():

    print("\n" + "=" * 60, flush=True)
    print(f"PARTITIONING: {trait}", flush=True)
    print("=" * 60, flush=True)

    trait_dir = out_dir / trait

    trait_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    counts = Counter()

    source_columns = (
        ft3_columns if trait == "FT3"
        else columns
    )

    with ExitStack() as stack:

        fin = stack.enter_context(
            gzip.open(source, "rt")
        )

        reader = csv.DictReader(
            fin, delimiter="\t"
        )

        missing = (
            set(source_columns)
            - set(reader.fieldnames)
        )

        if missing:
            raise ValueError(
                f"Missing columns: {missing}"
            )

        writers = {}

        for chrom in range(1, 23):

            path = (
                trait_dir /
                f"chr{chrom:02d}.tsv.gz.part"
            )

            fout = stack.enter_context(
                gzip.open(
                    path,
                    "wt",
                    compresslevel=3
                )
            )

            writer = csv.writer(
                fout,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writerow(columns)

            writers[chrom] = writer

        for i, row in enumerate(reader, 1):

            values = [
                row[c] for c in source_columns
            ]

            chrom = int(values[1])

            if chrom not in writers:

                raise ValueError(
                    f"Unexpected chromosome: {chrom}"
                )

            writers[chrom].writerow(values)

            counts[chrom] += 1

            if i % 2000000 == 0:

                print(
                    f"{trait}: {i:,} variants",
                    flush=True
                )

    total = sum(counts.values())

    if total != expected[trait]:

        raise RuntimeError(
            f"{trait}: expected "
            f"{expected[trait]:,}, "
            f"observed {total:,}"
        )

    for chrom in range(1, 23):

        temporary = (
            trait_dir /
            f"chr{chrom:02d}.tsv.gz.part"
        )

        final = (
            trait_dir /
            f"chr{chrom:02d}.tsv.gz"
        )

        temporary.replace(final)

        summary.append({
            "Trait": trait,
            "Chromosome": chrom,
            "Variants": counts[chrom],
            "Size_MB": round(
                final.stat().st_size / 1024**2,
                3
            )
        })

    print(f"\nTotal variants: {total:,}")
    print(f"Chromosomes: {len(counts)}")
    print("Variant count validation: PASSED")

    print(
        f"Saved: {trait_dir}",
        flush=True
    )

summary_file = (
    root / "04_Harmonization/"
    "Step04A_Chromosome_Summary.csv"
)

with open(
    summary_file, "w", newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "Trait",
            "Chromosome",
            "Variants",
            "Size_MB"
        ]
    )

    writer.writeheader()
    writer.writerows(summary)

assert len(summary) == 88

print("\n" + "=" * 60)
print("FINAL PARTITION SUMMARY")
print("=" * 60)

for trait in datasets:

    records = [
        r for r in summary
        if r["Trait"] == trait
    ]

    total = sum(
        r["Variants"] for r in records
    )

    size = sum(
        r["Size_MB"] for r in records
    )

    print(
        f"{trait:5s} | "
        f"{total:>10,} variants | "
        f"{len(records)} chromosomes | "
        f"{size:.2f} MB"
    )

print("\nTotal chromosome files:", len(summary))

print("\nSTEP 04A COMPLETED SUCCESSFULLY")

