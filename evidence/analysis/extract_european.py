import argparse
import csv
import gzip
import math
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

CASES = {
    "bmi_t2d": ("bmi", "finn-b-T2D"),
    "tg_chd": ("tg", "finn-b-I9_CHD"),
    "ldl_chd": ("ldl", "finn-b-I9_CHD"),
    "hdl_chd": ("hdl", "finn-b-I9_CHD"),
    "sbp_stroke": ("sbp", "finn-b-I9_STR"),
}
P_LIMIT = 1e-5
AUTOSOMES = {str(chrom).encode() for chrom in range(1, 23)}
BASES = {b"A", b"C", b"G", b"T"}
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
ASSOCIATION_FIELDS = (
    "SNP",
    "chr",
    "pos",
    "effect_allele",
    "other_allele",
    "beta",
    "se",
    "eaf",
    "pval",
)


def write_csv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def is_snv(ref, alt):
    return ref in BASES and alt in BASES and ref != alt


def compatible_alleles(ref, alt, a1, a2):
    pair = {ref, alt}
    return pair in ({a1, a2}, {a1.translate(COMPLEMENT), a2.translate(COMPLEMENT)})


def indices(handle, fields):
    columns = handle.readline().rstrip().split(b"\t")
    return [columns.index(field) for field in fields]


def number(value):
    return float(value) if value not in (b"NA", b"") else math.nan


def screen(path, dest):
    counts = Counter()
    candidates = []
    with gzip.open(path, "rb") as handle:
        ix = indices(
            handle,
            (b"SNP_ID", b"chrom", b"pos", b"ref", b"alt", b"beta", b"sebeta", b"pval"),
        )
        for line in handle:
            row = line.rstrip().split(b"\t")
            p = number(row[ix[-1]])
            if 0 <= p < P_LIMIT:
                counts["significant"] += 1
                snp, chrom, pos, ref, alt, beta, se, _ = (row[i] for i in ix)
                if (
                    chrom not in AUTOSOMES
                    or not is_snv(ref, alt)
                    or not snp.startswith(b"rs")
                ):
                    continue
                beta, se = number(beta), number(se)
                if not (math.isfinite(beta) and math.isfinite(se) and se > 0):
                    continue
                counts[snp] += 1
                candidates.append((snp, chrom, pos, ref, alt, p, abs(beta / se)))
    screened = [row for row in candidates if counts[row[0]] == 1]
    write_csv(
        dest,
        ("SNP", "chr", "pos", "ref", "alt", "p", "abs_z"),
        ((*[item.decode() for item in row[:5]], *row[5:]) for row in screened),
    )
    print(
        f"{path.name}: {counts['significant']} hits; {len(screened)} unique autosomal rsID SNVs",
        flush=True,
    )


def clump(screened, panel, plink, prefix):
    candidates = {row["SNP"].encode(): row for row in screened}
    panel_rows = defaultdict(list)
    with panel.with_suffix(".bim").open("rb") as handle:
        for line in handle:
            chrom, snp, _, pos, a1, a2 = line.split()
            if snp in candidates:
                panel_rows[snp].append((chrom, pos, a1, a2))
    eligible = []
    for snp, rows in panel_rows.items():
        if len(rows) != 1:
            continue
        chrom, pos, a1, a2 = rows[0]
        hit = candidates[snp]
        if chrom == hit["chr"].encode() and compatible_alleles(
            hit["ref"].encode(), hit["alt"].encode(), a1, a2
        ):
            eligible.append(
                (
                    hit["SNP"],
                    chrom.decode(),
                    pos.decode(),
                    a1.decode(),
                    a2.decode(),
                    hit["p"],
                    hit["abs_z"],
                )
            )

    eligible.sort(key=lambda row: (float(row[5]), -float(row[6]), row[0]))
    order_file = prefix.with_suffix(".clump-input.tsv")
    with order_file.open("w") as handle:
        handle.write("SNP\tP\n")
        for rank, (snp, *_) in enumerate(eligible, start=1):
            handle.write(f"{snp}\t{P_LIMIT * rank / (len(eligible) + 1):.16g}\n")
    subprocess.run(
        [
            str(plink),
            "--bfile",
            str(panel),
            "--clump",
            str(order_file),
            "--clump-kb",
            "10000",
            "--clump-r2",
            "0.001",
            "--clump-p1",
            str(P_LIMIT),
            "--clump-p2",
            str(P_LIMIT),
            "--out",
            str(prefix),
        ],
        check=True,
    )
    with prefix.with_suffix(".clumped").open() as handle:
        header = handle.readline().split()
        ids = [row[header.index("SNP")] for line in handle if (row := line.split())]
    eligible_by_id = {row[0]: row[:6] for row in eligible}
    if not ids or len(set(ids)) != len(ids):
        raise ValueError(f"Invalid clumped hits in {prefix}")
    return [eligible_by_id[snp] for snp in sorted(ids)], len(eligible)


def stats(beta, se, eaf, p):
    return all(math.isfinite(val) for val in (beta, se, eaf, p)) and (
        se > 0 and 0 < eaf < 1 and 0 <= p <= 1
    )


def unique_matches(rows):
    return [matches[0] for _, matches in sorted(rows.items()) if len(matches) == 1]


def pan_ukb(path, clumped):
    by_coordinate = defaultdict(list)
    for snp, chrom, pos, a1, a2, _ in clumped:
        by_coordinate[chrom.encode(), pos.encode()].append(
            (snp, a1.encode(), a2.encode())
        )
    matches = defaultdict(list)
    with gzip.open(path, "rb") as handle:
        ix = indices(
            handle,
            (
                b"beta_EUR",
                b"se_EUR",
                b"af_EUR",
                b"neglog10_pval_EUR",
                b"low_confidence_EUR",
            ),
        )
        for line in handle:
            chrom, pos, ref, alt, remainder = line.split(b"\t", 4)
            hits = by_coordinate.get((chrom, pos))
            if not hits or not is_snv(ref, alt):
                continue
            stats_columns = remainder.rstrip().split(b"\t")
            if stats_columns[ix[4] - 4] != b"false":
                continue
            beta, se, eaf, logp = (number(stats_columns[i - 4]) for i in ix[:4])
            if math.isnan(logp) or logp < 0:
                continue
            p = 10 ** (-logp)
            if not stats(beta, se, eaf, p):
                continue
            for snp, a1, a2 in hits:
                if compatible_alleles(ref, alt, a1, a2):
                    matches[snp].append(
                        (
                            snp,
                            chrom.decode(),
                            pos.decode(),
                            alt.decode(),
                            ref.decode(),
                            beta,
                            se,
                            eaf,
                            p,
                        )
                    )
    return unique_matches(matches)


def finngen(path, clumped):
    by_id = {
        snp.encode(): (chrom.encode(), a1.encode(), a2.encode())
        for snp, chrom, _, a1, a2, _ in clumped
    }
    matches = defaultdict(list)
    with gzip.open(path, "rb") as handle:
        ix = indices(handle, (b"beta", b"sebeta", b"maf", b"pval"))
        for line in handle:
            chrom, pos, ref, alt, ids, remainder = line.split(b"\t", 5)
            if not ids or not is_snv(ref, alt):
                continue
            hit_ids = set(ids.replace(b",", b";").split(b";")).intersection(by_id)
            for snp in hit_ids:
                panel_chrom, a1, a2 = by_id[snp]
                if chrom != panel_chrom or not compatible_alleles(ref, alt, a1, a2):
                    continue
                stats_columns = remainder.rstrip().split(b"\t")
                beta, se, eaf, p = (number(stats_columns[i - 5]) for i in ix)
                if stats(beta, se, eaf, p):
                    matches[snp].append(
                        (
                            snp.decode(),
                            chrom.decode(),
                            pos.decode(),
                            alt.decode(),
                            ref.decode(),
                            beta,
                            se,
                            eaf,
                            p,
                        )
                    )
    return unique_matches(matches)


def extract(args, trait, outcome):
    screened = read_csv(args.work / f"{args.case}_screened.csv")
    variants, reference_n = clump(
        screened, args.panel, args.plink, args.work / args.case
    )
    mvp_positions = {row["SNP"]: row["pos"] for row in screened}
    write_csv(
        args.dest / f"{args.case}_discovery.csv",
        ("SNP", "chr", "pos_grch37", "a1", "a2", "pval", "pos_grch38"),
        ((*row, mvp_positions[row[0]]) for row in variants),
    )
    exposure = pan_ukb(args.inputs / f"panukb-{trait}.tsv.bgz", variants)
    outcome = finngen(args.inputs / f"{outcome}.tsv.gz", variants)
    write_csv(args.dest / f"{args.case}_exposure.csv", ASSOCIATION_FIELDS, exposure)
    write_csv(args.dest / f"{args.case}_outcome.csv", ASSOCIATION_FIELDS, outcome)
    counts = (len(screened), reference_n, len(variants), len(exposure), len(outcome))
    write_csv(
        args.dest / f"{args.case}_counts.csv",
        (
            "screened",
            "in_ld_panel",
            "discovered",
            "exposure_available",
            "outcome_available",
        ),
        [counts],
    )
    print(
        f"{args.case}: screened, LD reference, clumped, exposure, outcome = {counts}",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(
        description="Screen MVP discovery and extract exact Pan-UKB EUR and FinnGen R5 variants."
    )
    parser.add_argument("step", choices=("screen", "extract"))
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--dest", type=Path, default=Path("evidence/data/european"))
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--plink", type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    trait, outcome = CASES[args.case]
    if args.step == "screen":
        screen(
            args.inputs / f"mvp-{trait}.tsv.gz", args.work / f"{args.case}_screened.csv"
        )
    else:
        if args.panel is None or args.plink is None:
            parser.error("extract requires --panel and --plink")
        args.dest.mkdir(parents=True, exist_ok=True)
        extract(args, trait, outcome)


if __name__ == "__main__":
    main()
