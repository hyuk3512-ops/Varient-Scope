# Deployment Guide

## Streamlit Community Cloud

1. Push this project to a GitHub repository.
2. Go to Streamlit Community Cloud.
3. Create a new app from the GitHub repository.
4. Set the main file path:

```text
app/streamlit_app.py
```

5. Deploy.

## Files Needed In The Repository

Keep these files and folders:

```text
app/
src/
data/panels/
data/processed/hg002_qc_summary.json
data/processed/demo_annotated_variants.tsv
data/processed/hg002_panel_vep_annotations.tsv
requirements.txt
README.md
DEPLOYMENT.md
.streamlit/config.toml
```

Do not upload large raw data files such as FASTQ, BAM, CRAM, or full research datasets.

## Notes

- The deployed app cannot read local Windows paths such as `D:\VariantScope\...`.
- Use the built-in demo summary for dashboard preview.
- Use the upload option when testing a local VCF in the cloud app.
- This tool is for research and education only, not clinical diagnosis.

