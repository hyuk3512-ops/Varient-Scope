# VariantScope

Research and education MVP for WES/WGS VCF interpretation, variant QC,
annotation review, prioritization, and report generation.

## First Milestone

The first milestone is a VCF QC summary for the GIAB HG002 GRCh38 benchmark VCF:

- total variant count
- SNP count
- indel count
- multi-allelic count
- transition/transversion ratio
- variant count by chromosome

The second milestone adds a demo annotation and prioritization workflow:

- annotated variant table
- hereditary cancer gene-panel flagging
- ClinVar/gnomAD/consequence-based scoring
- top variant ranking
- report preview

## Example

```powershell
python .\src\vcf_qc.py --vcf D:\VariantScope\data\giab\HG002\HG002_GRCh38_v5.0q_smvar.vcf.gz --out .\data\processed\hg002_qc_summary.json
```

## Run Dashboard

```powershell
python -m pip install -r requirements.txt
python -m streamlit run .\app\streamlit_app.py
```

## Deploy

For external sharing, deploy the app to Streamlit Community Cloud with this main file:

```text
app/streamlit_app.py
```

See `DEPLOYMENT.md` for the deployment checklist.

The demo annotation table is intentionally small and lives at:

```text
data/processed/demo_annotated_variants.tsv
```

Replace it with real Ensembl VEP output in the next milestone.

## Create Real HG002 VEP Subset

Start with a small hereditary cancer panel subset instead of the full HG002 VCF:

```powershell
python .\src\extract_panel_variants.py --vcf D:\VariantScope\data\giab\HG002\HG002_GRCh38_v5.0q_smvar.vcf.gz --regions .\data\panels\hereditary_cancer_regions_grch38.bed --out .\data\processed\hg002_hereditary_cancer_subset.vcf --limit 50
```

Annotate that subset with Ensembl VEP REST:

```powershell
python .\src\ensembl_vep_rest.py --vcf .\data\processed\hg002_hereditary_cancer_subset.vcf --out .\data\processed\hg002_panel_vep_annotations.tsv --limit 50
```

The Streamlit sidebar can switch between the real HG002 VEP subset and the education demo table.
