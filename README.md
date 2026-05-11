# EOPC GWAS: Germline Risk Factors for Early-Onset Pancreatic Cancer

Case-control association study of 3,364 candidate germline variants on chromosome 18, nominated by a CRISPR/Cas9 functional screen in primary pancreatic ductal cells.

**Cohort:** 473 EOPC patients (diagnosed < 50 years) | 891 cancer-free controls

## Key Findings

The lead signal at **chr18:26,157,915 (C>T)** maps to *PSMA8* (proteasome subunit), with OR = 2.61 and p = 9.28 x 10^-12. A secondary signal maps to *EPG5*, an autophagy regulator (OR = 1.52, p = 4.99 x 10^-6). Both top hits implicate **protein homeostasis pathways** in EOPC susceptibility, and the convergence of CRISPR functional evidence with germline association statistics strengthens the case for follow-up.

| Rank | Position | REF/ALT | OR | P-value | Gene |
|------|----------|---------|------|---------|------|
| 1 | chr18:26,157,915 | C/T | 2.61 | 9.28 x 10^-12 | *PSMA8* |
| 2 | chr18:45,877,886 | C/T | 1.52 | 4.99 x 10^-6 | *EPG5* |
| 3 | chr18:69,384,208 | 47bp del | 2.12 | 2.86 x 10^-5 | Intergenic |

<p align="center">
  <img src="results/manhattan_plot.png" width="80%" alt="Manhattan plot"/>
</p>

<p align="center">
  <img src="results/qq_plot.png" width="80%" alt="QQ plot"/>
</p>

## Methods

- **QC:** Sample/variant call rate (>95%), HWE in controls (p > 1e-6), MAF > 1%. Post-QC: 1,491 variants, 1,364 samples.
- **Model:** Firth-penalized logistic regression adjusting for age, sex, BMI, and PC1-PC5 (genomic inflation factor lambda = 1.004).
- **Multiple testing:** Bonferroni correction at study-specific threshold (0.05/1,491 = 3.35 x 10^-5). Also report BH FDR.
- **Sensitivity:** 9-covariate model including smoking history confirms lead variant (OR = 2.52, p = 2.83 x 10^-9). Lead variant is robust across additive, dominant, and recessive genetic models.

Full methods and interpretation: [Analysis_Report.md](Analysis_Report.md)

## Repository Structure

```
eopc_gwas/
├── notebooks/
│   ├── 01_data_exploration.ipynb     # VCF/phenotype profiling, covariate comparison
│   ├── 02_qc_and_association.ipynb   # PLINK2 QC, Firth regression, sensitivity analysis
│   └── 03_results_visualization.ipynb # Manhattan/QQ plots, gene annotation, abstract
├── results/
│   ├── top100_variants.csv           # Top 100 associated variants
│   ├── full_results.csv              # All variant results
│   ├── manhattan_plot.png
│   ├── qq_plot.png
│   └── ...                           # Additional QC and diagnostic plots
├── data/
│   └── README.md                     # Data description (raw data not included)
├── Analysis_Report.md                # Detailed methods and interpretation
├── environment.yml                   # Conda environment (includes PLINK2)
└── requirements.txt                  # pip requirements
```

## Reproducibility

```bash
# Conda (recommended -- installs PLINK2 automatically)
conda env create -f environment.yml
conda activate eopc-gwas

# Or pip (requires manual PLINK2 install)
pip install -r requirements.txt

# Run notebooks in order
jupyter notebook notebooks/
```

| Step | Notebook | Description | Runtime |
|------|----------|-------------|---------|
| 1 | `01_data_exploration.ipynb` | VCF/phenotype exploration, PLINK phenotype file creation | ~2 min |
| 2 | `02_qc_and_association.ipynb` | PLINK2 QC, HWE validation, Firth regression | ~5 min |
| 3 | `03_results_visualization.ipynb` | Manhattan/QQ plots, multiple testing, gene annotation | ~2 min |

**Requirements:** Python >= 3.8, PLINK2 (v2.0.0-a.7+), pysam, pandas, numpy, scipy, matplotlib, seaborn, statsmodels.

## Tools

PLINK2 for variant QC and association testing. Python (pysam, pandas, scipy, matplotlib, seaborn) for data exploration and visualization. Claude (Anthropic) was used as a coding assistant for debugging and documentation; all analytical decisions are independent.
