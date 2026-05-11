# Data

Raw data files are not included in this repository. To reproduce the analysis, place the following files in this directory:

1. `candidate_EOPC_variants.vcf.gz` - Germline variant calls for 3,364 candidate variants on chromosome 18 (bgzip-compressed VCF)
2. `phenotypes.tsv.gz` - Sample phenotypes (gzip-compressed TSV)

**Expected phenotype columns:**

| Column | Description |
|--------|-------------|
| `#sample_id` | Unique sample identifier |
| `pancreas_cancer` | Case/control status (1=case, 0=control) |
| `age` | Age at enrollment |
| `ancestry` | Self-reported ancestry |
| `smoking_history` | Smoking status (0/1/2) |
| `bmi` | Body mass index |
| `sex` | Biological sex (1=male, 2=female) |
| `PC1`-`PC5` | Ancestry principal components |

The VCF contains genotype calls from genome sequencing of 473 EOPC patients (diagnosed < 50 years) and 891 cancer-free controls, restricted to chromosome 18 variants nominated by a CRISPR/Cas9 functional screen.
