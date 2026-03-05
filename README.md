# Bioinformatics in Nutrigenomics

This repository contains an integrated pipeline for **Nutrigenomics Analysis**, bridging the gap between genetic variants (SNPs) and clinical phenotypes through bioinformatics.

## 🧬 Project Overview
The project focuses on the functional analysis of genetic variants related to metabolism, nutrition, and chronic diseases. It integrates data from multiple biological databases (GTEx, GWAS Catalog, dbSNP, ClinVar, KEGG) to visualize and understand the molecular mechanisms of nutrigenetic variants.

## 🚀 Key Features
- **Tissue-Specific Expression:** Analysis of Gene Expression (TPM) across tissues using GTEx Portal data.
- **Pathway Enrichment:** Mapping genes to KEGG metabolic pathways (Lipid, Carbohydrate, One-Carbon metabolism, etc.).
- **Variant Impact Analysis:** Visualization of variant effects on gene expression and metabolic flux.
- **Advanced Visualization:** High-resolution heatmaps and interactive **Sankey Diagrams** showing the flow from Variants → Tissues → Biological Processes → Diseases.

## 📂 Repository Structure
- `analisis_genetico_Xphase.py`: Systematic phases of genetic and statistical analysis.
- `analisis_genetico_6phase_Sankey.py`: Generation of interactive Sankey diagrams using Holoviews and Bokeh.
- `*.csv`: Processed datasets and annotation tables.

## 🛠️ Requirements
- **Python 3.11+**
- **Libraries:** Pandas, Matplotlib, Seaborn, Plotly, Holoviews, Bokeh, Openpyxl.

