from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path
from typing import Iterable

import requests


SERVER = "https://rest.ensembl.org"
ENDPOINT = "/vep/homo_sapiens/region"
MAX_BATCH_SIZE = 100


def vcf_records(path: Path, limit: int | None = None) -> list[dict]:
    records = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos, variant_id, ref, alt_field = fields[:5]
            panel_gene = parse_info_value(fields[7], "PANEL_GENE")
            chrom_for_vep = chrom.removeprefix("chr")
            for alt in alt_field.split(","):
                if alt.startswith("<") or alt == "*":
                    continue
                records.append(
                    {
                        "chrom": chrom,
                        "chrom_for_vep": chrom_for_vep,
                        "pos": int(pos),
                        "id": variant_id if variant_id != "." else f"{chrom}:{pos}:{ref}>{alt}",
                        "ref": ref,
                        "alt": alt,
                        "panel_gene": panel_gene or "",
                        "vep_input": f"{chrom_for_vep} {pos} {variant_id} {ref} {alt} . . .",
                    }
                )
                if limit and len(records) >= limit:
                    return records
    return records


def parse_info_value(info: str, key: str) -> str | None:
    prefix = f"{key}="
    for part in info.split(";"):
        if part.startswith(prefix):
            return part.removeprefix(prefix)
    return None


def fetch_vep(records: list[dict]) -> list[dict]:
    responses = []
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    params = {
        "canonical": 1,
        "mane": 1,
        "pick": 1,
        "variant_class": 1,
        "hgvs": 1,
    }

    for start in range(0, len(records), MAX_BATCH_SIZE):
        batch = records[start : start + MAX_BATCH_SIZE]
        payload = {"variants": [record["vep_input"] for record in batch]}
        response = requests.post(
            SERVER + ENDPOINT,
            headers=headers,
            params=params,
            data=json.dumps(payload),
            timeout=60,
        )
        response.raise_for_status()
        responses.extend(response.json())
        time.sleep(0.2)

    return responses


def write_annotation_tsv(records: list[dict], vep_results: list[dict], out_path: Path) -> None:
    by_input = {result.get("input"): result for result in vep_results}
    fields = [
        "chrom",
        "pos",
        "ref",
        "alt",
        "gene",
        "consequence",
        "impact",
        "clinvar_significance",
        "gnomad_af",
        "existing_variation",
        "disease_context",
    ]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for record in records:
            result = by_input.get(record["vep_input"], {})
            transcript = pick_transcript(result)
            colocated = result.get("colocated_variants", []) or []
            existing_ids = sorted({item.get("id", "") for item in colocated if item.get("id")})
            clinvar = sorted(
                {
                    value
                    for item in colocated
                    for value in normalize_clinvar(item.get("clin_sig") or item.get("clinical_significance"))
                }
            )

            writer.writerow(
                {
                    "chrom": record["chrom"],
                    "pos": record["pos"],
                    "ref": record["ref"],
                    "alt": record["alt"],
                    "gene": transcript.get("gene_symbol") or record["panel_gene"],
                    "consequence": "&".join(transcript.get("consequence_terms", []))
                    or result.get("most_severe_consequence", ""),
                    "impact": transcript.get("impact", ""),
                    "clinvar_significance": ";".join(clinvar) if clinvar else "",
                    "gnomad_af": "",
                    "existing_variation": ";".join(existing_ids),
                    "disease_context": "Hereditary breast/ovarian cancer panel subset",
                }
            )


def pick_transcript(result: dict) -> dict:
    transcripts = result.get("transcript_consequences", []) or []
    if not transcripts:
        return {}
    for transcript in transcripts:
        if transcript.get("pick"):
            return transcript
    return transcripts[0]


def normalize_clinvar(value) -> list[str]:
    if not value:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Annotate a small VCF subset with Ensembl VEP REST.")
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=50)
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    records = vcf_records(args.vcf, args.limit)
    if not records:
        raise SystemExit(f"No VCF records found in {args.vcf}")
    print(f"Sending {len(records)} variants to Ensembl VEP REST")
    results = fetch_vep(records)
    write_annotation_tsv(records, results, args.out)
    print(f"Wrote VEP annotation TSV: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

