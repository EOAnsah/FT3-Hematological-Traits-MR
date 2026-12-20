
import gzip
import csv
import math
from pathlib import Path
from collections import Counter

root = Path.cwd()

raw_dir = root / "01_Raw_GWAS"
out_dir = root / "02_Cleaned_GWAS"
log_dir = root / "Logs"

datasets = {
    "Hb": "hgb_N172925_narrow_form.tsv.gz",
    "Hct": "hct_N173039_narrow_form.tsv.gz",
    "RBC": "rbc_N172952_narrow_form.tsv.gz"
}

sample_sizes = {
    "Hb": 172925,
    "Hct": 173039,
    "RBC": 172952
}

required = [
    "ID_dbSNP49", "CHR", "BP",
    "REF", "ALT", "EFFECT",
    "SE", "P", "ALT_FREQ", "MA_FREQ"
]

output_columns = [
    "SNP", "CHR", "BP",
    "A1", "A2", "BETA",
    "SE", "P", "EAF", "MAF", "N"
]

all_qc = []

for trait, filename in datasets.items():

    source = raw_dir / filename

    destination = out_dir / f"{trait}_QC.tsv.gz"

    temporary = out_dir / f"{trait}_QC.tsv.gz.part"

    qc = Counter()

    print("\n" + "=" * 60, flush=True)
    print(f"PROCESSING: {trait}", flush=True)
    print(f"INPUT: {source.name}", flush=True)
    print("=" * 60, flush=True)

    with gzip.open(source, "rt") as fin, \
         gzip.open(
             temporary,
             "wt",
             compresslevel=3
         ) as fout:

        reader = csv.DictReader(
            fin,
            delimiter="\t"
        )

        missing = set(required) - set(reader.fieldnames)

        if missing:
            raise ValueError(
                f"Missing columns: {missing}"
            )

        writer = csv.writer(
            fout,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow(output_columns)

        for row in reader:

            qc["Total"] += 1

            if qc["Total"] % 2000000 == 0:

                print(
                    f"Processed: {qc['Total']:,} | "
                    f"Retained: {qc['Retained']:,}",
                    flush=True
                )

            snp = row["ID_dbSNP49"]

            if not (
                snp.startswith("rs")
                and snp[2:].isdigit()
            ):

                qc["Invalid_rsID"] += 1
                continue

            try:

                chrom = int(row["CHR"])
                pos = int(row["BP"])

                beta = float(row["EFFECT"])
                se = float(row["SE"])
                p = float(row["P"])

                eaf = float(row["ALT_FREQ"])
                maf = float(row["MA_FREQ"])

            except (ValueError, TypeError):

                qc["Invalid_numeric"] += 1
                continue

            if chrom not in range(1, 23):

                qc["Non_autosomal"] += 1
                continue

            if pos <= 0:

                qc["Invalid_position"] += 1
                continue

            a1 = row["ALT"].upper()
            a2 = row["REF"].upper()

            if (
                a1 not in {"A", "C", "G", "T"}
                or a2 not in {"A", "C", "G", "T"}
                or a1 == a2
            ):

                qc["Non_SNP"] += 1
                continue

            if not all(
                math.isfinite(x)
                for x in [beta, se, p, eaf, maf]
            ):

                qc["Non_finite"] += 1
                continue

            if se <= 0:

                qc["Invalid_SE"] += 1
                continue

            if not 0 <= p <= 1:

                qc["Invalid_P"] += 1
                continue

            if not 0 < eaf < 1:

                qc["Invalid_EAF"] += 1
                continue

            if not 0 <= maf <= 0.5:

                qc["Invalid_MAF"] += 1
                continue

            if maf < 0.01:

                qc["MAF_below_0.01"] += 1
                continue

            if abs(maf - min(eaf, 1-eaf)) > 0.002:

                qc["Frequency_inconsistent"] += 1
                continue

            writer.writerow([
                snp,
                chrom,
                pos,
                a1,
                a2,
                beta,
                se,
                max(p, 1e-300),
                eaf,
                maf,
                sample_sizes[trait]
            ])

            qc["Retained"] += 1

            if p < 5e-8:
                qc["GWS_retained"] += 1

            if {a1, a2} in [
                {"A", "T"},
                {"C", "G"}
            ]:
                qc["Palindromic_retained"] += 1

    if qc["Retained"] == 0:

        raise RuntimeError(
            f"No variants retained for {trait}"
        )

    temporary.replace(destination)

    print("\n===== QC SUMMARY =====")

    for key, value in qc.items():

        print(f"{key}: {value:,}")

    print(
        f"Retention: "
        f"{100*qc['Retained']/qc['Total']:.2f}%"
    )

    print(f"Saved: {destination}")

    all_qc.append({
        "Trait": trait,
        **dict(qc)
    })

    # Save QC after each completed dataset

    fields = ["Trait"] + sorted({
        key
        for record in all_qc
        for key in record
        if key != "Trait"
    })

    with open(
        log_dir / "Step02B1_Blood_GWAS_QC.csv",
        "w",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            restval=0
        )

        writer.writeheader()
        writer.writerows(all_qc)

print("\n" + "=" * 60)
print("STEP 02B.1 COMPLETED SUCCESSFULLY")
print("=" * 60)

