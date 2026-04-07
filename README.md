# fakevcf

`fakevcf.sh` is a Bash-based generator for synthetic VCF files.

Its purpose is to quickly create fake VCF datasets for testing tools, pipelines, or parsers that consume the VCF format, without needing to use real biological data.

The script generates:

- a valid VCF header (`VCFv4.2`)
- plausible positions on a chosen chromosome
- variant types including `SNP`, `INDEL`, `MNP`, and `SV`
- biallelic and multiallelic sites
- simple valid genotypes such as `0/0`, `0/1`, `1/1`, `./.`, and `1/2` when multiallelic mode is enabled
- output either to `stdout` or to a file
- reproducible generation with `--seed`

## Requirements

- Bash

## Installation

Clone the GitHub repository:

```bash
git clone https://github.com/BaptisteHerlemont/Fake_bioinfo_data_maker.git
cd Fake_bioinfo_data_maker
```

Make the script executable:

```bash
chmod +x fakevcf.sh
```

Show the help message:

```bash
./fakevcf.sh --help
```

## Quick start

Minimal command:

```bash
./fakevcf.sh --samples 2 --sites 10
```

This generates a VCF on standard output with:

- 2 samples
- 10 variant sites
- the default mix of variant types
- unphased genotypes

To write directly to a file:

```bash
./fakevcf.sh --samples 2 --sites 10 --output test.vcf
```

## Concrete examples

### 1. Generate a small VCF containing only SNPs

```bash
./fakevcf.sh --samples 1 --sites 100 --variant-types SNP --output test1.vcf
```

Use cases:

- test a VCF parser on a simple input
- verify that a tool can read many records for a single sample

### 2. Generate a mixed cohort with an explicit variant distribution

```bash
./fakevcf.sh \
  --samples 10 \
  --sites 500 \
  --pct-snp 60 \
  --pct-indel 20 \
  --pct-mnp 10 \
  --pct-sv 10 \
  --output cohort.vcf
```

Use cases:

- simulate a cohort-style VCF
- test pipeline robustness across several variant classes

### 3. Generate one site for many samples

```bash
./fakevcf.sh \
  --samples 20 \
  --sites 1 \
  --pct-hom-ref 20 \
  --pct-het 50 \
  --pct-hom-alt 20 \
  --pct-missing 10 \
  --output one_site_many_samples.vcf
```

Use cases:

- test display or parsing of a single VCF row with many sample columns
- validate genotype distribution handling

### 4. Generate a mix of biallelic and multiallelic sites

```bash
./fakevcf.sh \
  --samples 8 \
  --sites 200 \
  --pct-biallelic 70 \
  --pct-multiallelic 30 \
  --output mixed_allelicity.vcf
```

Use cases:

- test support for multiple ALT alleles
- verify multiallelic genotype handling

### 5. Generate multiallelic sites with `1/2`-style genotypes

```bash
./fakevcf.sh \
  --samples 6 \
  --sites 50 \
  --allelicity multiallelic \
  --pct-hom-ref 20 \
  --pct-het 30 \
  --pct-hom-alt 20 \
  --pct-missing 10 \
  --pct-genotype-12 20 \
  --seed 42 \
  --output multiallelic.vcf
```

Use cases:

- test a VCF reader on genotypes like `0/2` or `1/2`
- reproduce the exact same file using `--seed`

### 6. Generate structural variants only

```bash
./fakevcf.sh \
  --samples 4 \
  --sites 100 \
  --variant-types SV \
  --sv-types DEL,DUP,INV,INS \
  --output sv_only.vcf
```

Use cases:

- test support for symbolic ALT alleles such as `<DEL>`
- verify handling of `INFO/SVTYPE` and `INFO/END`

## Reproducibility

The `--seed` parameter makes generation deterministic:

```bash
./fakevcf.sh --samples 3 --sites 20 --seed 123 --output run1.vcf
./fakevcf.sh --samples 3 --sites 20 --seed 123 --output run2.vcf
```

The generated files will be identical.

## Script behavior

The script intentionally produces a simple VCF:

- `##fileformat=VCFv4.2`
- standard VCF columns
- `FORMAT=GT`
- unphased genotypes using `/`
- `INFO=.` for simple variants
- minimal `INFO` fields with `SVTYPE` and `END` for `SV`

This is not meant to be a biologically realistic simulator. It is a structured test-data generator designed for technical validation.

## Example command table

| Goal | Command |
| --- | --- |
| Generate a simple VCF on standard output | `./fakevcf.sh --samples 2 --sites 10` |
| Write output to a file | `./fakevcf.sh --samples 2 --sites 10 --output test.vcf` |
| Generate SNPs only | `./fakevcf.sh --samples 1 --sites 100 --variant-types SNP --output snp.vcf` |
| Force a variant distribution | `./fakevcf.sh --samples 10 --sites 500 --pct-snp 60 --pct-indel 20 --pct-mnp 10 --pct-sv 10 --output cohort.vcf` |
| Force a genotype distribution | `./fakevcf.sh --samples 20 --sites 1 --pct-hom-ref 20 --pct-het 50 --pct-hom-alt 20 --pct-missing 10 --output one_site.vcf` |
| Mix biallelic and multiallelic sites | `./fakevcf.sh --samples 8 --sites 200 --pct-biallelic 70 --pct-multiallelic 30 --output mixed.vcf` |
| Generate `1/2` genotypes | `./fakevcf.sh --samples 6 --sites 50 --allelicity multiallelic --pct-hom-ref 20 --pct-het 30 --pct-hom-alt 20 --pct-missing 10 --pct-genotype-12 20 --output multiallelic.vcf` |
| Generate SVs only | `./fakevcf.sh --samples 4 --sites 100 --variant-types SV --sv-types DEL,DUP,INV,INS --output sv.vcf` |
| Get reproducible output | `./fakevcf.sh --samples 3 --sites 20 --seed 123 --output seeded.vcf` |

## Options table

| Option | Description | Expected value | Default |
| --- | --- | --- | --- |
| `--samples` | Number of samples | integer `>= 1` | `1` |
| `--sites` | Number of variant sites | integer `>= 1` | `10` |
| `--output` | Output file path | path | standard output |
| `--seed` | Seed for reproducible generation | integer `>= 0` | random |
| `--chrom` | Chromosome name | text | `chr1` |
| `--start-pos` | Starting position | integer `>= 1` | `1000` |
| `--sample-prefix` | Prefix for sample names | text | `sample` |
| `--variant-types` | Restrict allowed variant types | CSV list among `SNP,INDEL,MNP,SV` | all |
| `--sv-types` | Restrict allowed SV types | CSV list among `DEL,DUP,INV,INS` | `DEL,DUP,INV,INS` |
| `--allelicity` | Force allelicity mode | `biallelic`, `multiallelic`, `mixed` | `mixed` |
| `--max-alt-alleles` | Maximum ALT alleles on a multiallelic site | integer `>= 1` | `3` |
| `--pct-snp` | Percentage of SNPs | integer `0-100` | unset |
| `--pct-indel` | Percentage of INDELs | integer `0-100` | unset |
| `--pct-mnp` | Percentage of MNPs | integer `0-100` | unset |
| `--pct-sv` | Percentage of SVs | integer `0-100` | unset |
| `--pct-hom-ref` | Percentage of `0/0` genotypes | integer `0-100` | `40` if no genotype distribution is provided |
| `--pct-het` | Percentage of heterozygous genotypes | integer `0-100` | `30` if no genotype distribution is provided |
| `--pct-hom-alt` | Percentage of `1/1` or `x/x` genotypes | integer `0-100` | `20` if no genotype distribution is provided |
| `--pct-missing` | Percentage of missing `./.` genotypes | integer `0-100` | `10` if no genotype distribution is provided |
| `--pct-genotype-12` | Percentage of `1/2`-style genotypes | integer `0-100` | `0` |
| `--pct-biallelic` | Percentage of biallelic sites | integer `0-100` | unset |
| `--pct-multiallelic` | Percentage of multiallelic sites | integer `0-100` | unset |
| `--help` | Show help | none | n/a |

## Validation rules

The script explicitly rejects invalid cases, for example:

- `--samples 0`
- `--sites 0`
- percentage totals different from `100`
- `--variant-types` combined with `--pct-snp/--pct-indel/--pct-mnp/--pct-sv`
- `--allelicity` combined with `--pct-biallelic/--pct-multiallelic`
- `--pct-genotype-12` when multiallelic sites are not possible

## VCF output structure

The generated file contains at least:

```text
##fileformat=VCFv4.2
#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  ...
```

Example of a simple record:

```text
chr1    1000    .    A    G    .    PASS    .    GT    0/1    1/1
```

Example of a record with multiple ALT alleles:

```text
chr1    1010    .    T    A,C    .    PASS    .    GT    1/2    0/2
```

Example of a structural variant:

```text
chr1    1200    .    G    <DEL>    .    PASS    SVTYPE=DEL;END=1400    GT    0/1
```

