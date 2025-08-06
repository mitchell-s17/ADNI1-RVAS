# ADNI Rare Variant Analysis Workflow for Alzheimer's Disease

## Overview

This repository contains a computational workflow for rare variant analysis in Alzheimer's Disease (AD) using data from the Alzheimer's Disease Neuroimaging Initiative (ADNI). The pipeline implements the MIRAGE (MIxture model based Rare variant Analysis on GEnes) method to identify rare genetic variants associated with AD risk.

**Citation:** This workflow has been developed based on the methodology described in:
> Xiong, W., Cai, J., Li, R., Wen, C., & Tan, H. (2022). Rare Variant Analysis and Molecular Dynamics Simulation in Alzheimer's Disease Identifies Exonic Variants in FLG. *Genes*, 13(5), 838. https://pmc.ncbi.nlm.nih.gov/articles/PMC9141140/

## Study Design

- **Dataset**: Alzheimer's Disease Neuroimaging Initiative (ADNI-1)
- **Sample Size**: 389 individuals (175 AD cases, 214 cognitively normal controls)
- **Final Analysis**: 308 individuals (137 AD cases, 171 controls) after quality control
- **Variant Focus**: Rare variants with minor allele frequency (MAF) 0.005-0.01
- **Target Variants**: Non-synonymous exonic variants
- **Analysis Method**: MIRAGE rare variant association study (RVAS)

## Workflow Structure

### 01. Data Preparation
**Purpose**: Initial data preprocessing and phenotype preparation
- Extract column headers from ADNIMERGE dataset to ensure all necessary variables are available and use correct names for downstream analyses.
- Prepare phenotype files with case/control status. Filter samples to cases (AD) and controls (CN), retaining only relevant individuals for association analysis (FID/IID lists, covariate tables). 
- Filter genetic data to match phenotype samples, retaining only the genotype data for filtered samples, aligning the genetic data with phenotype files to avoid sample mismatches.
- Perform demographic analysis and statistical testing to identify possible confounders.

**Key Files**:
- `ADNIMERGE_filtered.csv`: Filtered phenotype data
- `cov_pheno.txt`: Covariate and phenotype file for analysis
- `demographic_analysis/`: Statistical comparisons between groups

### 02. Quality Control
**Purpose**: Pre-imputation quality control and genome coordinate conversion
- Apply standard GWAS quality control filters:
  - Minor allele frequency ≥ 0.5%
  - Hardy-Weinberg equilibrium p ≤ 1×10⁻⁵
  - Individual missingness ≤ 5%
  - SNP missingness ≤ 5%
  - NOTE: max-MAF not included to reduce pre-imputation filtering errors. 
- Convert genome coordinates from hg18 to hg19 using LiftOver to ensure compatibility with reference panels for imputation (not required for cohorts post-ADNI1).
- Check variants against HRC reference panel.
- Apply HRC-recommended updates. 

**Quality Control Thresholds**:
- MAF: ≥ 0.005
- HWE: p ≤ 1×10⁻⁵
- Individual missingness: ≤ 5%
- SNP missingness: ≤ 5%

**Reference Panel**: HRC (Haplotype Reference Consortium) HRC-1000G-check-bim-v4.2
> https://www.chg.ox.ac.uk/~wrayner/tools/

### 03. Phasing
**Purpose**: Haplotype phasing preparation for imputation
- Perform haplotype phasing using ShapeIt2
- Convert phased data to  chromosome-specific VCF format for imputation

**ShapeIt2:**
>https://mathgen.stats.ox.ac.uk/genetics_software/shapeit/shapeit.html

**ShapeIt2 Scaffolds/Genetic maps:**
>https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20140404_data_for_phase3_paper/shapeit2_scaffolds/

### 04. Imputation
**Purpose**: Whole-genome imputation using Michigan Imputation Server. Uses a reference panel to statistically infer genotypes at common and rare variants not directly genotyped, greatly increasing variant coverage for association testing.
- Upload phased VCF files to Michigan Imputation Server
- Download and extract imputed results
- Process encrypted zip files with provided password 

**Settings:**
   - Reference Panel: HRC r1.1
   - Array Build: GRCh37/hg19
   - Phasing Engine: Off
   - Mode: Quality Control & Imputation

**Michigan Imputation Server:**
>https://imputationserver.sph.umich.edu/#!

### 05. Post-Imputation Quality Control
**Purpose**: Filter imputed variants by quality metrics, to remove low-confidence and monomorphic variants, retaining only reliable rare variants for downstream association analyses.
- Imputation quality (R²) > 0.3
- MAF filtering: 0.005 ≤ MAF ≤ 0.01 (rare variants focus)
- Remove SNPs and samples with high missingness
- Apply Hardy-Weinberg equilibrium testing

**Filtering Criteria**:
- R² > 0.3 (imputation quality)
- 0.005 ≤ MAF ≤ 0.01
- Individual missingness ≤ 5%
- SNP missingness ≤ 5%
- HWE p ≤ 1×10⁻⁵

### 06. Annotation
**Purpose**: Functional annotation and variant prioritisation
- Convert QC'd VCF files back to PLINK for processing.
- Download ANNOVAR annotation databases (RefGene, dbNSFP)
- Annotate variants with functional consequences
- Extract non-synonymous exonic variants (stopgain, stoploss, nonsynonymous SNVs). These are most likely to be protein-altering (potentially functionally relevant) rare coding variants, which are most likely to be implicated in rare variant association studies.

**Annotation Sources**:
- RefGene (gene annotation)
- dbNSFP v4.1a (functional predictions)
- PolyPhen-2, SIFT, CADD scores

**ANNOVAR:**
>https://annovar.openbioinformatics.org/en/latest/

### 07. MIRAGE Analysis
**Purpose**: Rare variant association testing using MIRAGE method
- Match phenotype data to genetic samples. This ensures sample metadata matches the precise order in genotype data, avoiding sample mislabeling in association testing.
- Prepare variant grouping based on functional predictions:
	- **Group 1**: Likely deleterious variants (PolyPhen-2 < 0.1, CADD ≥ 10, or SIFT < 0.05)
	- **Group 2**: Variants with uncertain or benign effects
  Format genotype and annotation data into the specific structure needed for gene-level rare variant burden/association tests in MIRAGE.
- Gene-variant association testing with MIRAGE, which performs statistical tests to identify genes with an excess rare-variant burden in cases vs. controls, controlling for annotation-defined variant groups.


## Requirements

### Software Dependencies
- **Python 3.x** with packages:
  - pandas, numpy, matplotlib, seaborn
  - scipy (statistical testing)
- **R 4.x** with packages:
  - data.table, vcfR, dplyr
  - mirage (rare variant analysis)
- **PLINK 1.9/2.0** (genetic data manipulation)
- **bcftools** (VCF file processing)
- **ShapeIt2** (haplotype phasing)
- **ANNOVAR** (variant annotation)
- **LiftOver** (genome coordinate conversion)

### External Resources
- **Michigan Imputation Server** account
- **HRC reference panel** files
- **ANNOVAR databases**: RefGene, dbNSFP v4.1a
- **Genetic maps** (GRCh37/hg19)
- **LiftOver chain files** (hg18ToHg19)

### System Requirements
- **Operating System**: Linux/Unix (WSL for Windows)
- **Memory**: ≥ 128GB RAM recommended for imputation QC
- **Storage**: ≥ 7GB free space
- **Computing**: Multi-core CPU (≥ 8 cores recommended)


## Usage

### Quick Start
1. **Prepare Input Data**: Place ADNIMERGE file and genetic data in `inputs/` directory
2. **Configure Paths**: Update file paths in each script's user-defined section
3. **Run Workflow**: Execute scripts sequentially by section. 

## Output Files

### Key Results
- `mirage_association_results.csv`: Gene-level association results
- `mirage_detailed_results.csv`: Variant-level detailed results
- `demographic_analysis/`: Statistical comparisons between AD and control groups

### Intermediate Files
- `ADNIMERGE_filtered.csv`: Quality-controlled phenotype data
- `*_phased_chr*.haps/.sample`: Phased haplotype data
- `chr*_filtered.vcf.gz`: Post-imputation filtered variants
- `*_anno.hg19_multianno.vcf`: Functionally annotated variants

## Results Interpretation

### MIRAGE Output
- **Bayes Factor (BF)**: Evidence for gene-phenotype association
  - BF > 3: Substantial evidence
  - BF > 10: Strong evidence
  - BF > 100: Decisive evidence
- **Posterior Probability**: Probability of association given the data
  - PP > 0.8: High confidence

## Quality Control Metrics

Monitor these metrics throughout the workflow:
- Sample retention rates at each QC step
- Variant counts before/after filtering
- Imputation quality distributions
- Hardy-Weinberg equilibrium test results
- Allele frequency distributions

## Citation

If you use this workflow, please cite:

```
Xiong, W., Cai, J., Li, R., Wen, C., & Tan, H. (2022). Rare Variant Analysis and 
Molecular Dynamics Simulation in Alzheimer's Disease Identifies Exonic Variants in FLG. 
Genes, 13(5), 838. https://doi.org/10.3390/genes13050838
```

## Licence

This workflow is provided for academic and research purposes. Please ensure compliance with ADNI data use agreements and cite appropriately.


**Last Updated**: August 2025  
**Version**: 1.0  



░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#######░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░###░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░###░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░####░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░░░###░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░░░░░###░░░░░░░░░░###░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░#░░░░░░#####░░░░░░░░░░###░░░░░░░░######░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░####░░░░####░░░░░░░░░░░░###░░░░░░########░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░#######░####░░░░░░░░░░░░░░###░░░░#####░░###░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░####░#######░░░░░░░░░░░░░░###░░░#####░░░░####░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░######░░░░#####░░░░░░░░░░░░░░░###░░####░░░░░░░########░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░##░░░░░░░░░░░░░░░░░########░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░######░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░####░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░#░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░░░░░░░░░░░######░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░###########░░░░░░░░############░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░###░░░░░░░░###░░░░░░##░░░░░░░░░###░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░###░░####░░░░░##░░░░##░░##░░░░░░░░##░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░##░░░░░░░░░░░░░#######░░░░░░░░░░░░##░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░##░░░░░░░░░░░░░░#######░░░░░░░░░░░░░#░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░##░░░░░░░░░░░░##░░░░##░░░░░░░░░░░░##░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░###░░░░░░░░░###░░░░░░###░░░░░░░░░###░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░############░░░░░░░░░###########░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░#####░░░░░░░░░░░░░░░░░####░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
