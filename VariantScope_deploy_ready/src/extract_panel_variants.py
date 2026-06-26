from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Iterable, TextIO


def open_text(path: Path, mode: str = "rt") -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def load_regions(path: Path) -> dict[str, list[tuple[int, int, str]]]:
    regions: dict[str, list[tuple[int, int, str]]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        chrom, start, end, gene = line.split("\t")[:4]
        regions.setdefault(chrom, []).append((int(start), int(end), gene))
    return regions


def overlapping_gene(
    chrom: str,
    pos: int,
    regions: dict[str, list[tuple[int, int, str]]],
) -> str | None:
    for start, end, gene in regions.get(chrom, []):
        if start <= pos <= end:
            return gene
    return None


def extract_panel_variants(
    vcf_path: Path,
    regions_path: Path,
    out_path: Path,
    limit: int,
) -> int:
    regions = load_regions(regions_path)
    written = 0

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open_text(vcf_path) as source, out_path.open("w", encoding="utf-8") as out:
        for line in source:
            if line.startswith("##"):
                out.write(line)
                continue

            if line.startswith("#CHROM"):
                out.write('##INFO=<ID=PANEL_GENE,Number=1,Type=String,Description="Overlapping panel gene">\n')
                out.write(line)
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue

            chrom = fields[0]
            pos = int(fields[1])
            gene = overlapping_gene(chrom, pos, regions)
            if gene is None:
                continue

            info = fields[7]
            fields[7] = f"{info};PANEL_GENE={gene}" if info not in {"", "."} else f"PANEL_GENE={gene}"
            out.write("\t".join(fields) + "\n")
            written += 1

            if written >= limit:
                break

    return written


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Extract a small panel-region VCF subset.")
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--regions", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=50)
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    count = extract_panel_variants(args.vcf, args.regions, args.out, args.limit)
    print(f"Wrote {count} panel-region variants to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

