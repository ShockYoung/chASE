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
3. Test each SNV against the allelic ratio in DNA, using a Poisson and a binomial model.
4. Combine the SNV p-values within each gene, weighted by RNA read depth (Edgington, Stouffer, harmonic mean and ACAT).
5. Apply Benjamini-Hochberg correction to the Poisson + Edgington p-value.

A gene is reported as ASE when **FDR < 0.05** and the **mean RNA-DNA allele frequency difference > 0.1**.

## Matched DNA and RNA

chASE compares RNA with the DNA of the sample given by `-t`, so the DNA and RNA should come from the same tissue.

| RNA to test | `-n` | `-t` | `-s` |
|---|---|---|---|
| Tumor | Normal sample | Tumor sample | Somatic VCF file |
| Normal tissue | Normal sample | Normal sample | Leave out |

The normal DNA is also used to select heterozygous germline variants (allele frequency between 0.05 and 0.95).

## Requirements

- Python 3
- pandas, numpy, scipy, statsmodels, pysam

```bash
pip install pandas numpy scipy statsmodels pysam
```

## Usage

```bash
mkdir -p results results_normal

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

# Normal tissue RNA: use the normal sample for both -n and -t, and leave out -s
python chASE.py \
    -id SAMPLE01 \
    -g germline.annotated.vcf \
    -n NORMAL_ID \
    -t NORMAL_ID \
    -rna normal_rna.bam \
    -o results_normal
```

For normal tissue RNA, do not use `-tcga`: it always picks the tumor sample from the barcodes and ignores `-t`. In this mode the `AF_tumorDNA` column holds the normal DNA values, `delta_AF_DNA` is 0, and the `AF_tumorRNA` and `DP_tumorRNA` columns hold the normal RNA values.

| Option | Description |
|---|---|
| `-id`, `--SAMPLEID` | Sample name, used as the output file prefix |
| `-s`, `--SOMATIC` | Somatic VCF file (optional; somatic variants are skipped if not given) |
| `-g`, `--GERMLINE` | Germline VCF file |
| `-n`, `--NORMAL` | Text that identifies the normal column in the VCF header (default: `normal`) |
| `-t`, `--TUMOR` | Text that identifies the column of the DNA matched to the RNA, normally the tumor (default: `tumor`) |
| `-cn`, `--COPYNUMBER` | Allele-specific copy number file (optional) |
| `-rna`, `--RNA` | RNA BAM file |
| `-o`, `--OUTPATH` | Output directory; it must already exist |
| `-tcga`, `--TCGA` | Detect the normal and tumor columns from TCGA barcodes |
| `--version` | Show the version and exit |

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

chASE writes three files for `germline`, and three more for `somatic` when a somatic VCF file is given.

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

## Changelog

### v1.1.1

- **Bug fix:** the reference and alternate read counts in RNA are now taken directly from the BAM file. Before, they were recalculated as depth x allele frequency and rounded down, so a count could be one read too low.
- The expected count and the binomial test now use the number of reference and alternate reads. Before, they used the total depth, which can also include reads with other bases.
- **Poisson p-values, FDR and the final ASE calls can change slightly from v1.1.0.**
- **New columns:** `nREF_tumorRNA` and `nALT_tumorRNA` in `<ID>.<type>.chASE.txt` (`.` for indels).

### v1.1.0

- **Bug fix:** the binomial p-value (named `nbinom` in v1.0.0) now uses `1 - AF` as the expected DNA fraction when the reference allele is the major allele. In v1.0.0 it always used `AF`, which gave wrong values unless the DNA allele frequency was 0.5. Poisson p-values, FDR and the final ASE calls are not affected.
- **Bug fix:** the lower tail of the binomial test now includes the observed count. Before, a site where DNA and RNA were both 100% one allele got a p-value of 0.
- **One script:** `chASE_normal.py` is merged into `chASE.py`. The somatic VCF file is now optional, and normal tissue RNA is analyzed by giving the normal sample to both `-n` and `-t`. With Strelka2 input, the `FT` filter of the tumor sample no longer applies to normal tissue, so the number of tested genes and the FDR can differ slightly from `chASE_normal.py`.
- **Renamed columns:** `pASE_nbinom_*` is now `pASE_binom_*`. The v1.0.0 calculation set the size of the negative binomial to the observed read count, which makes it mathematically identical to a binomial test. Scripts that read the old column names need to be updated.
- **Compatibility:** now runs on pandas 2.0 and later.
- **New option:** `--version`.

### v1.0.0

- Original version used in the doctoral dissertation (May 2023).

## Citation

> Jo, S.-Y. *Genome-wide profiling of allele-specific expression in cancer.* Doctoral dissertation, Department of Medical Science, The Graduate School, Yonsei University (2023).

## Acknowledgements

The `acat_test` function was written by Ryan Neff, based on the [ACAT R package](https://github.com/yaowuliu/ACAT).
