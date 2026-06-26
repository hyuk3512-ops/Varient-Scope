from __future__ import annotations

import csv
from pathlib import Path


REQUIRED_COLUMNS = {
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene",
    "consequence",
    "impact",
    "clinvar_significance",
    "gnomad_af",
}


def load_gene_panel(path: Path) -> set[str]:
    genes: set[str] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        value = line.strip()
        if value and not value.startswith("#"):
            genes.add(value.upper())
    return genes


def load_annotated_variants(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Annotation file has no header: {path}")

        missing = REQUIRED_COLUMNS.difference(reader.fieldnames)
        if missing:
            missing_text = ", ".join(sorted(missing))
            raise ValueError(f"Annotation file is missing required columns: {missing_text}")

        rows = []
        for row in reader:
            normalized = {key: (value or "").strip() for key, value in row.items()}
            normalized["pos"] = int(normalized["pos"])
            normalized["gnomad_af"] = parse_float(normalized["gnomad_af"])
            rows.append(normalized)

    return rows


def parse_float(value: str) -> float | None:
    if value in {"", ".", "NA", "N/A", "None"}:
        return None
    return float(value)

