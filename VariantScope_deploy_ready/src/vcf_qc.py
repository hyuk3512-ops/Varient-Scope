from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path
from typing import Iterable, TextIO


TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
BASES = {"A", "C", "G", "T"}


def open_vcf(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def is_snp(ref: str, alt: str) -> bool:
    return ref in BASES and alt in BASES


def is_indel(ref: str, alt: str) -> bool:
    return len(ref) != len(alt)


def summarize_vcf(vcf_path: Path) -> dict:
    total = 0
    snps = 0
    indels = 0
    multi_allelic = 0
    transitions = 0
    transversions = 0
    by_chrom: Counter[str] = Counter()

    with open_vcf(vcf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue

            chrom, _pos, _variant_id, ref, alt_field = fields[:5]
            alts = alt_field.split(",")

            total += 1
            by_chrom[chrom] += 1
            if len(alts) > 1:
                multi_allelic += 1

            variant_has_snp = False
            variant_has_indel = False

            for alt in alts:
                if is_snp(ref, alt):
                    variant_has_snp = True
                    if (ref, alt) in TRANSITIONS:
                        transitions += 1
                    else:
                        transversions += 1
                elif is_indel(ref, alt):
                    variant_has_indel = True

            if variant_has_snp:
                snps += 1
            if variant_has_indel:
                indels += 1

    titv_ratio = None
    if transversions:
        titv_ratio = round(transitions / transversions, 4)

    return {
        "vcf": str(vcf_path),
        "total_variants": total,
        "snps": snps,
        "indels": indels,
        "multi_allelic": multi_allelic,
        "transitions": transitions,
        "transversions": transversions,
        "titv_ratio": titv_ratio,
        "variants_by_chromosome": dict(sorted(by_chrom.items())),
    }


def write_json(summary: dict, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")


def print_summary(summary: dict) -> None:
    print(f"VCF: {summary['vcf']}")
    print(f"Total variants: {summary['total_variants']:,}")
    print(f"SNPs: {summary['snps']:,}")
    print(f"Indels: {summary['indels']:,}")
    print(f"Multi-allelic variants: {summary['multi_allelic']:,}")
    print(f"Transitions: {summary['transitions']:,}")
    print(f"Transversions: {summary['transversions']:,}")
    print(f"Ti/Tv ratio: {summary['titv_ratio']}")
    print("Variants by chromosome:")
    for chrom, count in summary["variants_by_chromosome"].items():
        print(f"  {chrom}: {count:,}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Summarize basic QC metrics for a VCF file.")
    parser.add_argument("--vcf", required=True, type=Path, help="Input .vcf or .vcf.gz file")
    parser.add_argument("--out", type=Path, help="Optional JSON output path")
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if not args.vcf.exists():
        parser.error(f"VCF file does not exist: {args.vcf}")

    summary = summarize_vcf(args.vcf)
    print_summary(summary)

    if args.out:
        write_json(summary, args.out)
        print(f"Wrote JSON summary: {args.out}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

