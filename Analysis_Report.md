---
output:
  pdf_document: default
  html_document: default
---
# EOPC GWAS Analysis: Germline Risk Factors for Early-Onset Pancreatic Cancer

Case-control association study of 3,364 candidate germline variants on chromosome 18, nominated by a CRISPR/Cas9 functional screen in primary pancreatic ductal cells.

- **Cases:** 473 EOPC patients (diagnosed < 50 years)
- **Controls:** 891 cancer-free adults
- **Region:** Chromosome 18 (targeted candidate region)

---

## Background

A CRISPR/Cas9 functional screen in primary pancreatic ductal cells from a cancer-free donor with a family history of EOPC identified a candidate signal on chromosome 18. Genome sequencing data for 473 EOPC patients and 891 cancer-free adults was processed to generate germline variant calls for the top 3,364 variants from the screen. The goal of this analysis is to determine whether any of these variants are associated with pancreatic cancer risk.

**Analysis scope:**
1. **Data QC & preprocessing:** Inspect the VCF and phenotype file, perform quality-control checks, and document reasoning.
2. **Association analysis:** Identify variants associated with case/control status while accounting for confounders. Justify modeling choices.
3. **Results summary:** Provide a ranked list of the top 100 variants with genomic position, alleles, effect size, and significance.
4. **Visualization & interpretation:** Generate summary figures, write a conference abstract, and interpret findings.

---

## Key Findings

Results from the **primary 8-covariate model** (Firth-penalized logistic regression, λ = 1.004, N = 1,269):

| Rank | Position | REF/ALT | OR | P-value | Q-value | Bonf. | Gene |
|------|----------|---------|------|---------|---------|-------|------|
| 1 | chr18:26,157,915 | C/T | 2.61 | 9.28×10⁻¹² | 1.38×10⁻⁸ | Yes | **PSMA8** |
| 2 | chr18:45,877,886 | C/T | 1.52 | 4.99×10⁻⁶ | 3.72×10⁻³ | Yes | **EPG5** |
| 3 | chr18:69,384,208 | 47bp del⚠ | 2.12 | 2.86×10⁻⁵ | 1.42×10⁻² | Yes | Intergenic |

⚠ *47-bp AT dinucleotide repeat deletion, technically unreliable. Requires independent genotyping validation.*

**Biological interpretation:** Both top signals point to protein homeostasis: the proteasome pathway (PSMA8) and the autophagy pathway (EPG5). The fact that CRISPR functional evidence and germline association statistics both converge at PSMA8 strengthens the case for protein quality control genes in EOPC susceptibility. Known chr18 pancreatic cancer loci (rs1517037, SMAD4, SMAD7) showed at most nominal significance, which confirms the PSMA8 signal is a novel locus.

**Sensitivity concordance:** The lead variant is identical in both the 8- and 9-covariate models (OR = 2.61 vs. 2.52; p = 9.28×10⁻¹² vs. 2.83×10⁻⁹), with the stronger p-value in the reduced model reflecting recovered statistical power. It is also robust across genetic models: additive (p = 9.28×10⁻¹²), dominant (p = 2.87×10⁻¹⁰), recessive (p = 9.54×10⁻⁵). Overall: 3 Bonferroni-significant, 4 FDR-significant (q < 0.05).

---

## Analytical Approach

My general approach was to first understand the question: this is a study using variants obtained from a functional screen to perform a case-control association analysis. Before writing any code, I reviewed key papers and tutorials commonly used in the field (Uffelmann et al. 2021, Marees et al. 2018, and the GWASTutorial by Cloufield) to familiarize myself with standard steps, software, and best practices for this type of analysis. I then built a three-notebook pipeline: starting with basic data exploration and QC checks in Python, followed by all relevant variant- and sample-level QC using PLINK2, and finally association testing and results interpretation.

For the association model, I used Firth-penalized logistic regression because the case-control ratio is imbalanced (1:1.9) and many variants have low MAF where standard logistic regression produces biased estimates. The primary model adjusts for 8 covariates (age, sex, BMI, PC1–PC5), with Bonferroni correction at the study-specific threshold of 0.05/1,491 = 3.35×10⁻⁵ (not the genome-wide 5×10⁻⁸, which would be inappropriate for a candidate-region study).

### Notebook 1: Data Exploration

Before jumping into association testing, I explored the raw data to understand what we were working with. I inspected the VCF structure with `pysam`, profiled the phenotype file for missingness and covariate distributions, and ran statistical comparisons of covariates between cases and controls.

**Key observations:**
- Age differs between groups by design. Cases cluster below 50 (EOPC definition), controls span 25–65+
- Sex and BMI are well-balanced between cases and controls (chi-square p = 0.56, t-test p = 0.26)
- Smoking shows a modest but significant difference in ever-smoker rates (24.8% cases vs. 16.0% controls, p = 0.001)
- `smoking_history` has 16% missingness, the largest source of missing data. I flagged this as a concern for sample attrition in complete-case analysis and planned a sensitivity analysis around it
- Several principal components differ significantly between cases and controls, confirming population stratification that needs to be adjusted for
- PC1 vs. PC2 reveals 4–5 distinct ancestry clusters (EUR, AFR, EAS, SAS, AMR) with generally good case-control overlap but uneven ratios within some groups
- Created a PLINK-compatible phenotype file with proper case/control coding (1=control, 2=case) and validated sample ID overlap with the VCF

![Figure 1](results/phenotype_distributions.png)
**Figure 1.** Phenotype and covariate distributions for 1,364 samples. Top row: age distribution with early-onset cutoff at 50 years, BMI density, sex distribution. Bottom row: smoking history, PC1 vs. PC2 colored by case/control status, ancestry group composition.

### Notebook 2: QC & Association Testing

I converted the VCF to PLINK2 format and applied standard QC filters (sample/variant call rate, MAF, HWE). One deliberate choice was to test HWE in controls only (not all samples), since true disease associations can cause HWE deviation in cases. I validated this with 5 independent checks. I also tested for differential missingness between cases and controls, which can produce spurious associations from genotyping artifacts.

| Filter | Threshold | Variants removed |
|--------|-----------|-----------------|
| Sample call rate | ≥ 95% | 0 samples |
| Variant call rate | ≥ 95% | 186 |
| HWE p-value (controls only) | ≥ 1e-6 | 345 |
| Minor allele frequency | ≥ 1% | 1,342 |
| **Post-QC** | | **1,491 variants, 1,364 samples** |

**Key observations:**
- All 1,364 samples pass the 5% missingness threshold (range ~0.5–3%), so DNA quality is uniformly good
- MAF filter removes 1,342 variants (~40%), making it the largest single filter. The spike near MAF = 0 is expected for targeted chr18 sequencing
- 345 variants fail HWE in controls at p < 1×10⁻⁶, likely reflecting genotyping artifacts in repetitive or paralogous regions
- No variants show significant differential missingness between cases and controls
- Initial 9-covariate model (age, sex, smoking_history, bmi, PC1–PC5): N = 1,063, λ = 0.897 (deflated)
- Complete-case analysis dropped 301 samples (22%) due to missing covariate data, primarily driven by `smoking_history` (16% missing)
- Fisher's exact test confirmed attrition was non-differential between cases and controls (p = 0.373)
- Sensitivity analysis dropping `smoking_history`: N = 1,269, λ = 1.004 (well-calibrated). This fully resolves the deflation
- Lead variant is identical across both models: chr18:26,157,915 (OR = 2.61 vs. 2.52, consistent)
- I adopted the reduced 8-covariate model as primary; the 9-covariate model serves as a confirmatory sensitivity check

![Figure 2](results/qc_distributions.png)
**Figure 2.** Pre-QC metric distributions for 3,364 variants across 1,364 samples. Red dashed lines indicate thresholds. Top: sample and variant missingness. Bottom: MAF and HWE p-values (controls only).

![Figure 3](results/qc_post_distributions.png)
**Figure 3.** Post-QC metric distributions for 1,491 variants passing all filters. All metrics fall within acceptable ranges.

### Notebook 3: Visualization & Interpretation

I applied Bonferroni and FDR correction, generated Manhattan and QQ plots, annotated lead variants with gene information, and checked results against known chr18 pancreatic cancer loci.

**Key observations:**
- 3 variants reach Bonferroni significance (p < 3.35×10⁻⁵); 4 pass FDR (q < 0.05)
- Lead signal at chr18:26,157,915 (C>T) in PSMA8: OR = 2.61, p = 9.28×10⁻¹². Clearly separated from the background in the Manhattan plot
- Secondary signal at chr18:45,877,886 (C>T) in EPG5: OR = 1.52, p = 4.99×10⁻⁶
- Third Bonferroni-significant variant (chr18:69,384,208) is a 47-bp AT dinucleotide repeat deletion. I flagged this as technically unreliable due to PCR slippage and alignment artifacts
- Variant type breakdown: 74% SNVs in top 100 (vs. 76% overall), so no enrichment of artifact-prone variant types in top hits
- P-value histogram is approximately uniform under the null with a small spike at very low p-values, consistent with well-calibrated statistics and a handful of genuine associations
- Known chr18 pancreatic cancer loci (rs1517037, SMAD4, SMAD7) show at most nominal significance. The PSMA8 signal is a novel locus
- Both top signals point to protein homeostasis: proteasome pathway (PSMA8) and autophagy pathway (EPG5)

![Figure 4](results/manhattan_plot.png)
**Figure 4.** Manhattan plot of 1,491 QC-passing variants on chromosome 18 (reduced model, N = 1,269). Points colored by significance tier: blue (NS), green (nominal p < 0.05), orange (suggestive p < 10⁻⁴), red (Bonferroni). Red dashed line = Bonferroni threshold (3.35×10⁻⁵); blue dotted = suggestive threshold (10⁻⁴).

![Figure 5](results/qq_plot.png)
**Figure 5.** QQ plots comparing observed vs. expected p-value distributions. Left: reduced model (8 covariates, λ = 1.004, well-calibrated). Right: full model (9 covariates, λ = 0.897, systematically deflated). The side-by-side comparison shows that dropping `smoking_history` resolves the over-correction.

![Figure 6](results/qc_plots.png)
**Figure 6.** Diagnostic plots. Left: p-value histogram (approximately uniform with signal spike). Center: log(OR) distribution centered near zero. Right: volcano plot with Bonferroni-significant variants highlighted in red.

---

## Conference Abstract

**Background:** Germline genetic risk factors specific to early-onset pancreatic cancer (EOPC) remain poorly characterized. A CRISPR/Cas9 functional screen in primary pancreatic ductal cells from a cancer-free donor with a family history of EOPC identified candidate loci on chromosome 18. Given the functional evidence at this region, we hypothesized that germline variants at these loci may associate with EOPC risk.

**Methods:** We performed a case-control association study of 3,364 candidate variants in 473 EOPC patients (diagnosed <50 years) and 891 cancer-free controls. After quality control filtering for call rate, minor allele frequency, and Hardy-Weinberg equilibrium in controls, 1,491 variants were tested using Firth-penalized logistic regression adjusting for age, sex, BMI, and five ancestry principal components (λ = 1.004).

**Results:** Three variants reached Bonferroni significance. The lead signal at chr18:26,157,915 (C>T) mapped to PSMA8 (OR = 2.61, p = 9.28×10⁻¹²) and was robust across model specifications and genetic models. A secondary signal mapped to EPG5, an autophagy regulator (OR = 1.52, p = 4.99×10⁻⁶). Known chr18 pancreatic cancer loci (SMAD4, SMAD7) showed at most nominal significance.

**Conclusions:** The convergence of CRISPR functional evidence and germline association statistics at PSMA8 and EPG5 implicates protein homeostasis pathways in EOPC susceptibility, warranting replication in independent cohorts and functional follow-up.

---

## Limitations

- **No independent replication.** All findings are from a single discovery cohort; lead OR is susceptible to winner's curse.
- **Modest sample size.** Power is limited for variants with MAF < 5%.
- **Single chromosome, not genome-wide.** LD pruning, relatedness, heterozygosity, and sex checks could not be performed with chr18-only data.
- **No LD clumping.** Top 100 may contain correlated variants from the same signal rather than independent associations.
- **Positional gene annotation only.** Full functional annotation via Ensembl VEP, eQTL lookup (GTEx), and regulatory element overlap (ENCODE) is needed.
- **No rare variant analysis.** MAF ≥ 1% filter excluded 40% of variants. Gene-level burden tests (SKAT, SKAT-O) on rare variants within PSMA8 and EPG5 are a priority for follow-up.
---

## Reproducibility

```bash
# Conda (recommended, installs PLINK2 automatically)
conda env create -f environment.yml
conda activate eopc-gwas

# Or pip (requires manual PLINK2 install from https://www.cog-genomics.org/plink/2.0/)
pip install -r requirements.txt

# Run notebooks sequentially
jupyter notebook notebooks/
```

| Step | Notebook | Description | Time |
|------|----------|-------------|------|
| 1 | `01_data_exploration.ipynb` | VCF/phenotype exploration, covariate comparison, PLINK phenotype file | ~2 min |
| 2 | `02_qc_and_association.ipynb` | PLINK2 QC, HWE validation, Firth regression, sensitivity analysis | ~5 min |
| 3 | `03_results_visualization.ipynb` | Manhattan/QQ plots, multiple testing, gene annotation, summary report | ~2 min |

**Requirements:** Python ≥ 3.8, PLINK2 (v2.0.0-a.7+), pysam, pandas, numpy, scipy, matplotlib, seaborn, statsmodels, jupyter.

---

## References

1. Uffelmann E, Huang QQ, Munung NS, et al. Genome-wide association studies. *Nat Rev Methods Primers*. 2021;1:59. doi:10.1038/s43586-021-00056-9

2. Marees AT, de Kluiver H, Stringer S, et al. A tutorial on conducting genome-wide association studies: Quality control and statistical analysis. *Int J Methods Psychiatr Res*. 2018;27(2):e1608. doi:10.1002/mpr.1608

3. Klein AP, Wolpin BM, Risch HA, et al. Genome-wide association study identifies new susceptibility loci for pancreatic cancer. *Nat Commun*. 2018;9(1):556. doi:10.1038/s41467-018-02942-5

4. Hahn SA, Schutte M, Hoque AT, et al. DPC4, a candidate tumor suppressor gene at human chromosome 18q21.1. *Science*. 1996;271(5247):350–353. doi:10.1126/science.271.5247.350

5. Stolzenberg-Solomon RZ, et al. Genome-wide association study of pancreatic cancer in US populations. *Cancer Epidemiol Biomarkers Prev*. 2020.

**Software and tutorials:**
- PLINK2 v2.0.0-a.7: https://www.cog-genomics.org/plink/2.0/
- GWASTutorial (Cloufield): https://cloufield.github.io/GWASTutorial/
- Genomics Bootcamp PLINK tutorial: https://genomicsbootcamp.github.io/book/
