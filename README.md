# NULISA proteomics confirms *GBA1* rs3115534 as an African ancestry protein quantitative trait locus

<a href="https://gp2.org/"><img src="https://gp2.org/wp-content/uploads/2024/10/Screen-Shot-2020-10-13-at-2.48.11-PM.png" alt="GP2" height="28"></a> [![GP2 Open Science](https://img.shields.io/badge/-❤️%20Open%20Science-1f4e79?style=for-the-badge)](https://gp2.org/)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) 

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

**Lead Author(s):** [![Author: @pilaralv](https://img.shields.io/badge/Author-%40pilaralv-181717?logo=github)](https://github.com/pilaralv) [![Author: @meliseedwards](https://img.shields.io/badge/Author-%40meliseedwards-181717?logo=github)](https://github.com/meliseedwards)

**Last updated:** December 2026

## Summary
This is the online repository for the manuscript *"NULISA proteomics confirms GBA1 rs3115534 as an African ancestry protein quantitative trait locus"*.
We measured plasma GCase (GBA1) with the NULISA Neuro220 panel in three West African cohorts (TraPCAf, IPDGCAF-NG and Nigeria-PD; 959 individuals after QC). We tested whether rs3115534 genotype is associated with GCase protein level in each cohort (pQTL) and combined the cohorts in a fixed-effects meta-analysis. Each rs3115534-G risk allele lowers GCase by about 12%.

### Data statement
- Data used in this project come from the Global Parkinson's Genetics Program (GP2) release 13 ([DOI 10.5281/zenodo.24689857](https://doi.org/10.5281/zenodo.24689857)), together with NULISA Neuro220 plasma proteomic data.
- GP2 data can be requested through AMP PD (https://amp-pd.org).

### Helpful Links

- [GP2 Website](https://gp2.org/)
  - [GP2 Cohort Dashboard](https://gp2.org/cohort-dashboard-advanced/)
- [Introduction to GP2](https://movementdisorders.onlinelibrary.wiley.com/doi/10.1002/mds.28494)
  - [Other GP2 Manuscripts (PubMed)](https://pubmed.ncbi.nlm.nih.gov/?term=%22global+parkinson%27s+genetics+program%22)
- [NULISAseq Neuro220 Panel data sheet (Alamar Biosciences)](https://alamarbio.com/support-center/file/7b77214d-afca-4048-93c8-f540a5a1befc/Data-Sheet-NULISAseq-Neuro-220-Panel.pdf/)

---

# Repository orientation

<pre>
├── analyses/
│   ├── config.py
│   ├── 00_merge_NULISA_with_GP2_key.ipynb
│   ├── 01_extract_APOE_and_rs3115534_genotypes.ipynb
│   ├── 02_annotate_cohorts_with_genotypes.ipynb
│   ├── 03_plate_randomization.ipynb
│   ├── 04_APOE4_concordance_QC.ipynb
│   ├── 05_pQTL_rs3115534_GCase.ipynb
│   ├── 06_meta_analysis.ipynb
│   ├── 07_secondary_GBA1_variants.ipynb
│   ├── 08_cohort_demographics.ipynb
│   └── 09_GCase_vs_age_sex_phenotype.ipynb
├── scripts/
│   └── APOE_genotypes_PLINK_ped.py
├── LICENSE
└── README.md
</pre>

## Analysis notebooks
### Languages: Python
Run the notebooks in order from inside `analyses/`. Every notebook imports `config.py`, which holds the paths, the cohort table and the shared helpers.

| Directory | Notebook | Description | 
|---|---|---|
| `analyses/` | `config.py` | Paths (placeholders), cohort definitions, shared helpers | 
| `analyses/` | `00_merge_NULISA_with_GP2_key.ipynb` | Links NULISA NPQ exports to the GP2 master key, one cohort at a time | 
| `analyses/` | `01_extract_APOE_and_rs3115534_genotypes.ipynb` | Extracts *APOE* (WGS first, imputed otherwise) and rs3115534 genotypes with PLINK 2 |
| `analyses/` | `02_annotate_cohorts_with_genotypes.ipynb` | Adds rs3115534 and *APOE* genotypes to each cohort table | 
| `analyses/` | `03_plate_randomization.ipynb` | Tests sex, diagnosis, age and rs3115534 genotype against plate |
| `analyses/` | `04_APOE4_concordance_QC.ipynb` | Compares *APOE* genotype with APOE4 protein level and removes discordant samples | 
| `analyses/` | `05_pQTL_rs3115534_GCase.ipynb` | Per-cohort OLS regression of GCase on rs3115534, adjusted for age, sex and plate | 
| `analyses/` | `06_meta_analysis.ipynb` | Inverse-variance fixed-effects meta-analysis, % change per allele, forest plot |
| `analyses/` | `07_secondary_GBA1_variants.ipynb` | GCase in carriers of an additional *GBA1* coding variant | 
| `analyses/` | `08_cohort_demographics.ipynb` | Post-QC cohort numbers and rs3115534 genotype frequencies | 
| `analyses/` | `09_GCase_vs_age_sex_phenotype.ipynb` | GCase against age, sex and (exploratory) phenotype |
| `scripts/` | `APOE_genotypes_PLINK_ped.py` | Turns rs429358/rs7412 PLINK `.ped` genotypes into *APOE* e2/e3/e4 genotypes |

---

# Software

| Software | Version(s) | Resource URL | RRID | Notes |
|---|---|---|---|---|
| Python | 3.10.12 | https://www.python.org/ | RRID:SCR_008394 | Analyses and figures |
| pandas | 2.3.3 | https://pandas.pydata.org/ | RRID:SCR_018214 | Data handling |
| NumPy | 2.2.6 | https://numpy.org/ | RRID:SCR_008633 | Numerical operations |
| statsmodels | 0.15.0 | https://www.statsmodels.org/ | RRID:SCR_016074 | OLS regression (pQTL and covariate models) |
| SciPy | 1.15.3 | https://scipy.org/ | RRID:SCR_008058 | Chi-square, ANOVA, Pearson correlation, normal distribution |
| seaborn | 0.13.2 | https://seaborn.pydata.org/ | RRID:SCR_018132 | Plots |
| Matplotlib | 3.10.9 | https://matplotlib.org/ | RRID:SCR_008624 | Plots and combined figures |
| Pillow | 12.3.0 | https://python-pillow.org/ | – | Combining figure panels |
| PLINK | 2.0.0-a.7.0LM | https://www.cog-genomics.org/plink/2.0/ | RRID:SCR_001757 | Genotype extraction |
| gcsfuse | 3.8.0 | https://github.com/GoogleCloudPlatform/gcsfuse | – | Mounting GP2 release files |
| GenoTools | – | https://github.com/GP2code/GenoTools | [RRID] | Ancestry and genotype QC (GP2 release) |
| DRAGEN | 4.4.7 / IGG 4.6.0 | https://www.illumina.com/products/by-type/informatics-products/dragen-secondary-analysis.html | [RRID] | WGS variant calling and joint genotyping (GP2 release) |
| Illumina GenomeStudio | – | https://www.illumina.com/techniques/microarrays/array-data-analysis-experimental-design/genomestudio.html | RRID:SCR_010973 | NBA genotype calling with custom cluster files (GP2 carrier reports) |
| NULISAseqR | – | https://github.com/Alamar-Biosciences/NULISAseqR | – | NPQ normalization and sample QC |
| BioRender | – | https://www.biorender.com/ | RRID:SCR_018361 | Workflow figure   |

## AI use disclosure
Generative AI (Claude, Anthropic, via Claude Code) was used to help write and document the code in this repository. The study design, methods, parameter choices, and scientific interpretation are the authors' own. The authors have reviewed, edited, and tested the code, and take full responsibility for the results and for any inconsistencies in the code.
