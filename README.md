<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/chASE_logo_dark.svg">
    <img alt="chASE" src="assets/chASE_logo_light.svg" width="420">
  </picture>
</h1>

**chASE: chasing allele-specific expression throughout multi-omics data**

chASE detects genes with allele-specific expression (ASE) in cancer from a matched set of normal DNA, tumor DNA and tumor RNA sequencing data. It asks whether the allelic ratio seen in RNA departs from the ratio expected from the DNA, so that imbalance already explained by a copy number change is not called as ASE.

## How it works

1. Read heterozygous coding variants from annotated germline and somatic VCF files.
2. Count reference and alternate alleles at each position in the RNA BAM file.
3. Test each SNV against the allelic ratio in DNA, using a Poisson and a negative binomial model.
4. Combine the SNV p-values within each gene, weighted by RNA read depth (Edgington, Stouffer, harmonic mean and ACAT).
5. Apply Benjamini-Hochberg correction to the Poisson + Edgington p-value.

A gene is reported as ASE when **FDR < 0.05** and the **mean RNA-DNA allele frequency difference > 0.1**.

## Scripts

| Script | Expected allelic ratio | Variants tested | Use |
|---|---|---|---|
| `chASE.py` | Tumor DNA | Germline and somatic | Tumor RNA |
| `chASE_normal.py` | Normal DNA | Germline only | Adjacent normal tissue RNA |

`chASE_normal.py` keeps the `AF_tumorRNA` and `DP_tumorRNA` column names, but the values come from whichever RNA BAM file you supply. It accepts `-s` but ignores it.

## Requirements

- Python 3
- pandas, numpy, scipy, statsmodels, pysam

```bash
pip install pandas numpy scipy statsmodels pysam
```

## Usage

```bash
mkdir -p results

# Tumor RNA
python chASE.py \
    -id SAMPLE01 \
    -s somatic.annotated.vcf \
    -g germline.annotated.vcf \
    -n NORMAL_ID \
    -t TUMOR_ID \
    -cn copynumber.txt \
    -rna tumor_rna.bam \
    -o results

# Normal tissue RNA
python chASE_normal.py \
    -id SAMPLE01 \
    -g germline.annotated.vcf \
    -n NORMAL_ID \
    -t TUMOR_ID \
    -rna normal_rna.bam \
    -o results_normal
```

| Option | Description |
|---|---|
| `-id`, `--SAMPLEID` | Sample name, used as the output file prefix |
| `-s`, `--SOMATIC` | Somatic VCF file |
| `-g`, `--GERMLINE` | Germline VCF file |
| `-n`, `--NORMAL` | Text that identifies the normal column in the VCF header (default: `normal`) |
| `-t`, `--TUMOR` | Text that identifies the tumor column in the VCF header (default: `tumor`) |
| `-cn`, `--COPYNUMBER` | Allele-specific copy number file (optional) |
| `-rna`, `--RNA` | RNA BAM file |
| `-o`, `--OUTPATH` | Output directory; it must already exist |
| `-tcga`, `--TCGA` | Detect the normal and tumor columns from TCGA barcodes |

## Input

**VCF files**
- Uncompressed, from **Strelka2** (germline) or **Mutect2 with FilterMutectCalls** (somatic)
- Both normal and tumor sample columns
- Annotated with an `ANN` field in SnpEff format; variants without a protein change (HGVS.p) are skipped

**RNA BAM file**
- Coordinate-sorted and indexed, with the same chromosome names as the VCF files

**Copy number file (optional)**
- Tab-separated, with the columns `Chromosome`, `Start`, `End`, `Copy_Number`, `Major_Copy_Number` and `Minor_Copy_Number`
- Added to the output as annotation; not used in the statistical test

## Output

`chASE.py` writes three files each for `germline` and `somatic`. `chASE_normal.py` writes the `germline` files only.

| File | Content |
|---|---|
| `<ID>.<type>.chASE.txt` | Allele frequencies and annotation for each variant |
| `<ID>.<type>.chASE.report.txt` | Results for all tested genes |
| `<ID>.<type>.chASE.report.ASE_FDR.txt` | Genes that pass the ASE thresholds |

Main columns in the gene reports (values for several SNVs are separated by `|`):

| Column | Description |
|---|---|
| `AF_normalDNA`, `AF_tumorDNA`, `AF_tumorRNA` | Alternate allele frequency of each SNV |
| `delta_AF_DNA`, `delta_AF_RNA` | Mean absolute allele frequency difference |
| `expected_MA`, `observed_MA` | Expected and observed read counts of the major allele in RNA |
| `PE_tumorRNA` | Mean read error probability from mapping and base quality |
| `pASE_<model>_<method>` | Gene-level p-value for each model and combining method |
| `FDR` | Benjamini-Hochberg adjusted `pASE_Poisson_Edgington` |

SNVs are tested only when RNA depth is at least 5 and the mean read error probability is at most 0.1. Indels appear in the variant file but are not tested.

## Citation

> Jo, S.-Y. *Genome-wide profiling of allele-specific expression in cancer.* Doctoral dissertation, Department of Medical Science, The Graduate School, Yonsei University (2023).

## Acknowledgements

The `acat_test` function was written by Ryan Neff, based on the [ACAT R package](https://github.com/yaowuliu/ACAT).
