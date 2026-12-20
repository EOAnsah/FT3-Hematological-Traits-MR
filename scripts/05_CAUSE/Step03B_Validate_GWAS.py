
import csv
import gzip
import math
from pathlib import Path
from collections import defaultdict, Counter
from statistics import median

root = Path.cwd()
out = root / "03_Validation"

original = out / "Original_MR_Instruments.csv"

with open(original, newline="") as f:
    instruments = list(csv.DictReader(f))

assert len(instruments) == 361

datasets = {
    "Hb": root / "02_Cleaned_GWAS/Hb_QC.tsv.gz",
    "Hct": root / "02_Cleaned_GWAS/Hct_QC.tsv.gz",
    "RBC": root / "02_Cleaned_GWAS/RBC_QC.tsv.gz",
    "FT3": root.parent / (
        "MVMR/01_exposure_QC/"
        "cleaned_GWAS/FT3_QC.tsv.gz"
    )
}

complement = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C"
}

def number(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None

def close(a, b, rtol=1e-5, atol=1e-8):
    return (
        a is not None and b is not None
        and math.isclose(
            a, b,
            rel_tol=rtol,
            abs_tol=atol
        )
    )

def extract(dataset, path):

    target = {
        r["SNP"] for r in instruments
        if dataset == "FT3"
        or r["Trait"] == dataset
    }

    found = defaultdict(list)

    print(
        f"\nScanning {dataset}: "
        f"{len(target)} target SNPs",
        flush=True
    )

    with gzip.open(path, "rt") as f:

        reader = csv.DictReader(
            f, delimiter="\t"
        )

        for i, row in enumerate(reader, 1):

            if i % 2000000 == 0:
                print(
                    f"{dataset}: {i:,} rows scanned",
                    flush=True
                )

            snp = row[
                "rsid" if dataset == "FT3"
                else "SNP"
            ]

            if snp not in target:
                continue

            if dataset == "FT3":

                record = {
                    "CHR": row["chr"],
                    "BP": row["pos"],
                    "A1": row["Allele1"],
                    "A2": row["Allele2"],
                    "BETA": number(row["Effect"]),
                    "SE": number(row["StdErr"]),
                    "P": number(row["P.value"]),
                    "EAF": number(row["Freq1"]),
                    "N": number(row["N"])
                }

            else:

                record = {
                    "CHR": row["CHR"],
                    "BP": row["BP"],
                    "A1": row["A1"],
                    "A2": row["A2"],
                    "BETA": number(row["BETA"]),
                    "SE": number(row["SE"]),
                    "P": number(row["P"]),
                    "EAF": number(row["EAF"]),
                    "N": number(row["N"])
                }

            found[snp].append(record)

    print(
        f"{dataset}: "
        f"{len(found)}/{len(target)} unique SNPs found",
        flush=True
    )

    return found

def align(record, original, prefix):

    a1 = record["A1"].upper()
    a2 = record["A2"].upper()

    b1 = original[f"{prefix}_A1"].upper()
    b2 = original[f"{prefix}_A2"].upper()

    candidates = []

    if (a1, a2) == (b1, b2):
        candidates.append(("Direct", 1))

    if (a2, a1) == (b1, b2):
        candidates.append(("Swapped", -1))

    if a1 in complement and a2 in complement:

        c1 = complement[a1]
        c2 = complement[a2]

        if (c1, c2) == (b1, b2):
            candidates.append(("Complement", 1))

        if (c2, c1) == (b1, b2):
            candidates.append(
                ("Complement_swapped", -1)
            )

    if not candidates:
        return None, "Allele_mismatch"

    signs = {sign for _, sign in candidates}

    if len(signs) > 1:

        old_eaf = number(
            original[f"{prefix}_EAF"]
        )

        new_eaf = record["EAF"]

        if old_eaf is None or new_eaf is None:
            return None, "Ambiguous_palindrome"

        d1 = abs(new_eaf - old_eaf)
        d2 = abs(1-new_eaf - old_eaf)

        if (
            min(d1, d2) > 0.10
            or abs(d1-d2) < 0.10
        ):
            return None, "Ambiguous_palindrome"

        sign = 1 if d1 < d2 else -1
        mode = "Palindrome_frequency_aligned"

    else:
        mode, sign = candidates[0]

    aligned = dict(record)

    aligned["BETA"] *= sign

    if sign == -1 and aligned["EAF"] is not None:
        aligned["EAF"] = 1-aligned["EAF"]

    return aligned, mode

def compare(dataset, found):

    prefix = "FT3" if dataset == "FT3" else "Blood"

    selected = [
        r for r in instruments
        if dataset == "FT3"
        or r["Trait"] == dataset
    ]

    results = []

    for old in selected:

        snp = old["SNP"]

        result = {
            "Dataset": dataset,
            "Trait": old["Trait"],
            "SNP": snp,
            "Original_CHR": old["CHR"],
            "Original_BP": old["BP"],
            "Original_A1": old[f"{prefix}_A1"],
            "Original_A2": old[f"{prefix}_A2"],
            "Original_BETA": old[f"{prefix}_BETA"],
            "Original_SE": old[f"{prefix}_SE"],
            "Original_P": old[f"{prefix}_P"],
            "Original_EAF": old[f"{prefix}_EAF"],
            "Original_N": old[f"{prefix}_N"]
        }

        matches = found.get(snp, [])

        result["Candidate_count"] = len(matches)

        if not matches:
            result["Status"] = "Missing"
            results.append(result)
            continue

        position_matches = [
            m for m in matches
            if str(m["CHR"]) == old["CHR"]
            and str(m["BP"]) == old["BP"]
        ]

        if not position_matches:
            result["Status"] = "Coordinate_mismatch"
            results.append(result)
            continue

        compatible = []
        failures = []

        for m in position_matches:

            aligned, mode = align(
                m, old, prefix
            )

            if aligned is not None:
                compatible.append((aligned, mode))
            else:
                failures.append(mode)

        if len(compatible) != 1:

            if len(compatible) > 1:
                result["Status"] = "Duplicate_match"
            elif "Ambiguous_palindrome" in failures:
                result["Status"] = "Ambiguous_palindrome"
            else:
                result["Status"] = "Allele_mismatch"

            results.append(result)
            continue

        new, mode = compatible[0]

        result["Alignment"] = mode

        for field in ["BETA", "SE", "P", "EAF", "N"]:

            a = number(old[f"{prefix}_{field}"])
            b = new[field]

            result[f"GWAS_{field}"] = b

            result[f"{field}_abs_diff"] = (
                abs(a-b)
                if a is not None and b is not None
                else None
            )

            result[f"{field}_match"] = close(a, b)

        result["Status"] = (
            "Concordant"
            if result["BETA_match"]
            and result["SE_match"]
            else "Effect_discrepancy"
        )

        results.append(result)

    return results

all_results = []

for dataset, path in datasets.items():

    found = extract(dataset, path)

    results = compare(dataset, found)

    all_results.extend(results)

    counts = Counter(
        r["Status"] for r in results
    )

    print(f"\n===== {dataset} VALIDATION =====")

    for key, value in counts.items():
        print(f"{key}: {value}")

    for field in ["BETA", "SE", "P", "EAF"]:

        diffs = [
            r[f"{field}_abs_diff"]
            for r in results
            if r.get(f"{field}_abs_diff") is not None
        ]

        if diffs:

            print(
                f"{field} absolute difference: "
                f"median={median(diffs):.8g}; "
                f"max={max(diffs):.8g}"
            )

    del found

fields = list(dict.fromkeys(
    key
    for row in all_results
    for key in row
))

with open(
    out / "Step03B_GWAS_Concordance.csv",
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f, fieldnames=fields
    )

    writer.writeheader()
    writer.writerows(all_results)

summary = Counter(
    (r["Dataset"], r["Status"])
    for r in all_results
)

with open(
    out / "Step03B_Concordance_Summary.csv",
    "w",
    newline=""
) as f:

    writer = csv.writer(f)

    writer.writerow([
        "Dataset", "Status", "Count"
    ])

    for (dataset, status), count in sorted(
        summary.items()
    ):
        writer.writerow([
            dataset, status, count
        ])

print("\n" + "=" * 60)
print("FINAL CONCORDANCE SUMMARY")
print("=" * 60)

for (dataset, status), count in sorted(
    summary.items()
):
    print(f"{dataset:5s} {status:25s} {count}")

print("\nTotal comparison records:", len(all_results))

print("\nSTEP 03B COMPLETED")

