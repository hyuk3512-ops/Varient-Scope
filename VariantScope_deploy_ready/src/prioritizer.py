from __future__ import annotations


HIGH_IMPACT_TERMS = {
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
}

MODERATE_IMPACT_TERMS = {
    "missense_variant",
    "inframe_insertion",
    "inframe_deletion",
    "protein_altering_variant",
}


def score_variant(variant: dict, gene_panel: set[str]) -> tuple[int, list[str]]:
    score = 0
    reasons: list[str] = []

    clinvar = variant.get("clinvar_significance", "").lower()
    if "pathogenic" in clinvar and "likely" not in clinvar:
        score += 5
        reasons.append("ClinVar pathogenic")
    elif "likely_pathogenic" in clinvar or "likely pathogenic" in clinvar:
        score += 4
        reasons.append("ClinVar likely pathogenic")
    elif "conflicting" in clinvar:
        score -= 1
        reasons.append("ClinVar conflicting interpretation")

    consequence_terms = set(variant.get("consequence", "").split("&"))
    if consequence_terms.intersection(HIGH_IMPACT_TERMS) or variant.get("impact") == "HIGH":
        score += 3
        reasons.append("high-impact consequence")
    elif consequence_terms.intersection(MODERATE_IMPACT_TERMS) or variant.get("impact") == "MODERATE":
        score += 1
        reasons.append("protein-altering consequence")

    gnomad_af = variant.get("gnomad_af")
    if gnomad_af is not None:
        if gnomad_af < 0.001:
            score += 2
            reasons.append("rare in gnomAD")
        elif gnomad_af > 0.05:
            score -= 3
            reasons.append("common in gnomAD")

    gene = variant.get("gene", "").upper()
    if gene in gene_panel:
        score += 2
        reasons.append("in hereditary cancer gene panel")

    return score, reasons


def prioritize_variants(variants: list[dict], gene_panel: set[str]) -> list[dict]:
    prioritized = []
    for variant in variants:
        score, reasons = score_variant(variant, gene_panel)
        row = dict(variant)
        row["score"] = score
        row["priority_reasons"] = "; ".join(reasons) if reasons else "no priority rule matched"
        prioritized.append(row)

    return sorted(
        prioritized,
        key=lambda row: (row["score"], row.get("impact") == "HIGH", row.get("gene", "")),
        reverse=True,
    )

