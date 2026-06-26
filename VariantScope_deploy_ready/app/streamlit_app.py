from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from annotation_parser import load_annotated_variants, load_gene_panel  # noqa: E402
from prioritizer import prioritize_variants  # noqa: E402
from vcf_qc import summarize_vcf  # noqa: E402


DEFAULT_SUMMARY = ROOT / "data" / "processed" / "hg002_qc_summary.json"
DEFAULT_VCF = Path(r"D:\VariantScope\data\giab\HG002\HG002_GRCh38_v5.0q_smvar.vcf.gz")
DEFAULT_ANNOTATIONS = ROOT / "data" / "processed" / "demo_annotated_variants.tsv"
REAL_ANNOTATIONS = ROOT / "data" / "processed" / "hg002_panel_vep_annotations.tsv"
DEFAULT_PANEL = ROOT / "data" / "panels" / "hereditary_cancer_genes.txt"


def load_summary(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def load_priority_table(annotation_path: Path, panel_path: Path) -> pd.DataFrame:
    panel_genes = load_gene_panel(panel_path)
    variants = load_annotated_variants(annotation_path)
    prioritized = prioritize_variants(variants, panel_genes)
    df = pd.DataFrame(prioritized)
    df.insert(0, "variant", df.apply(format_variant_id, axis=1))
    df.insert(0, "rank", range(1, len(df) + 1))
    return df


def format_variant_id(row: pd.Series) -> str:
    return f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}"


def summarize_uploaded_file(uploaded_file) -> dict:
    suffix = ".vcf.gz" if uploaded_file.name.endswith(".gz") else ".vcf"
    with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
        tmp.write(uploaded_file.getbuffer())
        tmp_path = Path(tmp.name)

    try:
        return summarize_vcf(tmp_path)
    finally:
        tmp_path.unlink(missing_ok=True)


def format_number(value: int | float | None) -> str:
    if value is None:
        return "N/A"
    if isinstance(value, float):
        return f"{value:,.4f}"
    return f"{value:,}"


def metric_grid(summary: dict) -> None:
    first_row = st.columns(4)
    first_row[0].metric("Total variants", format_number(summary["total_variants"]))
    first_row[1].metric("SNPs", format_number(summary["snps"]))
    first_row[2].metric("Indels", format_number(summary["indels"]))
    first_row[3].metric("Ti/Tv", format_number(summary["titv_ratio"]))

    second_row = st.columns(3)
    second_row[0].metric("Multi-allelic", format_number(summary["multi_allelic"]))
    second_row[1].metric("Transitions", format_number(summary["transitions"]))
    second_row[2].metric("Transversions", format_number(summary["transversions"]))


def chromosome_table(summary: dict) -> list[dict]:
    rows = []
    for chrom, count in summary["variants_by_chromosome"].items():
        rows.append({"chromosome": chrom, "variants": count})
    return rows


def render_dashboard(summary: dict) -> None:
    st.caption(display_path(summary["vcf"]))
    metric_grid(summary)

    st.divider()
    st.subheader("Chromosome Distribution")
    rows = chromosome_table(summary)
    st.bar_chart(rows, x="chromosome", y="variants", height=360)
    st.dataframe(rows, use_container_width=True, hide_index=True)

    st.divider()
    st.subheader("QC Summary JSON")
    st.download_button(
        "Download QC JSON",
        data=json.dumps(summary, indent=2),
        file_name="qc_summary.json",
        mime="application/json",
    )


def render_annotation_tab(df: pd.DataFrame, annotation_path: Path) -> None:
    st.caption(display_path(annotation_path))

    cols = st.columns(4)
    cols[0].metric("Annotated variants", f"{len(df):,}")
    cols[1].metric("Genes", f"{df['gene'].nunique():,}")
    cols[2].metric("ClinVar P/LP", f"{clinvar_pathogenic_count(df):,}")
    cols[3].metric("High impact", f"{(df['impact'] == 'HIGH').sum():,}")

    st.divider()

    filter_cols = st.columns(4)
    selected_genes = filter_cols[0].multiselect("Gene", sorted(df["gene"].unique()))
    selected_impacts = filter_cols[1].multiselect("Impact", sorted(df["impact"].unique()))
    selected_clinvar = filter_cols[2].multiselect(
        "ClinVar",
        sorted(df["clinvar_significance"].unique()),
    )
    max_af = filter_cols[3].number_input(
        "Max gnomAD AF",
        min_value=0.0,
        max_value=1.0,
        value=1.0,
        step=0.001,
        format="%.4f",
    )

    filtered = filter_annotations(df, selected_genes, selected_impacts, selected_clinvar, max_af)
    st.dataframe(
        filtered[
            [
                "rank",
                "variant",
                "gene",
                "consequence",
                "impact",
                "clinvar_significance",
                "gnomad_af",
                "disease_context",
            ]
        ],
        use_container_width=True,
        hide_index=True,
    )


def render_priority_tab(df: pd.DataFrame) -> None:
    top = df.head(10)
    st.bar_chart(top, x="gene", y="score", height=320)
    st.dataframe(
        top[
            [
                "rank",
                "gene",
                "variant",
                "score",
                "clinvar_significance",
                "impact",
                "gnomad_af",
                "priority_reasons",
            ]
        ],
        use_container_width=True,
        hide_index=True,
    )

    st.download_button(
        "Download prioritized TSV",
        data=df.to_csv(sep="\t", index=False),
        file_name="prioritized_variants.tsv",
        mime="text/tab-separated-values",
    )


def render_report_tab(summary: dict | None, df: pd.DataFrame) -> None:
    top = df.head(5)
    st.subheader("Research Report Preview")
    if summary:
        st.write(
            {
                "sample_vcf": summary["vcf"],
                "total_variants": summary["total_variants"],
                "snps": summary["snps"],
                "indels": summary["indels"],
                "titv_ratio": summary["titv_ratio"],
            }
        )

    st.write("Top prioritized variants")
    for _, row in top.iterrows():
        st.markdown(
            f"**{int(row['rank'])}. {row['gene']} {row['variant']}**  \n"
            f"Consequence: `{row['consequence']}` | ClinVar: `{row['clinvar_significance']}` | "
            f"gnomAD AF: `{row['gnomad_af']}` | Score: `{row['score']}`  \n"
            f"Reason: {row['priority_reasons']}"
        )

    st.info(
        "Use the sidebar to switch between the real HG002 VEP subset and the "
        "education-focused pathogenic demo table."
    )


def clinvar_pathogenic_count(df: pd.DataFrame) -> int:
    clinvar = df["clinvar_significance"].str.lower()
    return int(clinvar.str.contains("pathogenic", regex=False).sum())


def filter_annotations(
    df: pd.DataFrame,
    genes: list[str],
    impacts: list[str],
    clinvar_terms: list[str],
    max_af: float,
) -> pd.DataFrame:
    filtered = df.copy()
    if genes:
        filtered = filtered[filtered["gene"].isin(genes)]
    if impacts:
        filtered = filtered[filtered["impact"].isin(impacts)]
    if clinvar_terms:
        filtered = filtered[filtered["clinvar_significance"].isin(clinvar_terms)]
    filtered = filtered[filtered["gnomad_af"].fillna(1.0) <= max_af]
    return filtered


def display_path(path: str | Path) -> str:
    path_obj = Path(path)
    try:
        return str(path_obj.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


def main() -> None:
    st.set_page_config(
        page_title="VariantScope",
        page_icon="VS",
        layout="wide",
        initial_sidebar_state="expanded",
    )

    st.title("VariantScope")
    st.caption("WES/WGS VCF quality summary, evidence review, and variant prioritization.")

    with st.sidebar:
        st.header("Input")
        source_options = ["Demo HG002 summary", "Upload VCF"]
        if DEFAULT_VCF.exists():
            source_options.insert(1, "Local VCF path")
        mode = st.radio(
            "Source",
            source_options,
            index=0,
        )

        st.header("Disease Mode")
        st.selectbox(
            "Panel",
            ["Hereditary breast/ovarian cancer"],
            index=0,
        )
        st.caption("Demo scoring uses a hereditary cancer gene panel.")
        annotation_options = {"Education demo annotations": DEFAULT_ANNOTATIONS}
        if REAL_ANNOTATIONS.exists():
            annotation_options = {"Real HG002 VEP subset": REAL_ANNOTATIONS, **annotation_options}
        annotation_label = st.selectbox("Annotation table", list(annotation_options.keys()))

    summary = None
    annotation_path = annotation_options[annotation_label]
    priority_df = load_priority_table(annotation_path, DEFAULT_PANEL)

    if mode == "Demo HG002 summary":
        if not DEFAULT_SUMMARY.exists():
            st.error(f"Demo summary not found: {DEFAULT_SUMMARY}")
            st.stop()
        summary = load_summary(DEFAULT_SUMMARY)

    elif mode == "Local VCF path":
        vcf_path_text = st.text_input("VCF path", value=str(DEFAULT_VCF))
        vcf_path = Path(vcf_path_text)
        if st.button("Run QC"):
            if not vcf_path.exists():
                st.error(f"VCF file not found: {vcf_path}")
                st.stop()
            with st.spinner("Reading VCF and calculating QC metrics..."):
                summary = summarize_vcf(vcf_path)
        else:
            st.info("Enter a local VCF path and click Run QC.")

    elif mode == "Upload VCF":
        uploaded_file = st.file_uploader("Upload .vcf or .vcf.gz", type=["vcf", "gz"])
        if uploaded_file is not None:
            with st.spinner("Reading uploaded VCF and calculating QC metrics..."):
                summary = summarize_uploaded_file(uploaded_file)
        else:
            st.info("Upload a VCF file to calculate QC metrics.")

    qc_tab, annotation_tab, priority_tab, report_tab = st.tabs(
        ["QC Summary", "Annotated Variants", "Priority Ranking", "Report Preview"]
    )

    with qc_tab:
        if summary:
            render_dashboard(summary)
        else:
            st.info("Run QC or select the demo summary to show VCF-level metrics.")

    with annotation_tab:
        render_annotation_tab(priority_df, annotation_path)

    with priority_tab:
        render_priority_tab(priority_df)

    with report_tab:
        render_report_tab(summary, priority_df)

    st.divider()
    st.caption(
        "Research and education only. This tool is not intended for clinical diagnosis "
        "or treatment decisions."
    )


if __name__ == "__main__":
    main()
