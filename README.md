# HybPhaser for Captus

This fork of [HybPhaser](https://github.com/LarsNauheimer/HybPhaser) detects and phases hybrids from [Captus](https://github.com/edgardomortiz/Captus) output, as well as from [HybPiper](https://github.com/mossmatters/HybPiper) output. In this README and in FIXES.md, "the original HybPhaser" means HybPhaser 2.1 in the [LarsNauheimer/HybPhaser](https://github.com/LarsNauheimer/HybPhaser) repository (commit `e3961b1`), from which this fork was made.

This fork adds:

- `captus_to_hybphaser.py`, which writes Captus output in the HybPiper layout that HybPhaser reads. HybPhaser's own logic is unchanged.
- Fixes to bugs in the original HybPhaser. Most of them also affect HybPiper users. See [FIXES.md](FIXES.md).
- A config option, `split_phased_read_pairs`, so phased reads can go back through Captus.

> [!IMPORTANT]
> **SNP values from this fork are lower than from the original HybPhaser.** The original HybPhaser has a bug in `1a_count_snps.R`: it counts each W (the ambiguity code for A or T) as three SNPs instead of one. This fork fixes the bug. For the same data, SNP proportions are therefore lower, and so is allele divergence: on HybPiper's test dataset with synthetic hybrids (see [Tests](FIXES.md#tests)), by 14–17% over all samples and loci, and by 11–19% per sample. Locus heterozygosity does not change. Do not compare these values, or thresholds chosen from them, between results of the two versions. On 22 December 2026, the bug was still in the latest version of the original HybPhaser (commit `e3961b1`). See [fix 1 in FIXES.md](FIXES.md#1-snp-counting-1a_count_snpsr).

HybPiper users can use this fork as before: give the HybPiper folder to `1_generate_consensus_sequences.sh` with `-p` and skip the Captus and converter steps below. The original HybPhaser README, which explains each part in detail, is [further below](#hybphaser).

**Contents:** [Overview](#overview) · [Installation](#installation) · [Walkthrough](#walkthrough) · [Converter reference](#converter-reference) · [Troubleshooting](#troubleshooting) · [Fixes and tests](#fixes-and-tests) · [Citation](#citation)

## Overview

<!-- Figure source: img/captus_workflow.dot (Graphviz). The command to redraw it is at the top of that file. -->
![Workflow. Raw reads go through Captus (clean, assemble, extract) and the converter into HybPhaser Parts 1, 2 and 3. Part 3 phases the clean reads; the phased reads go through Captus (assemble, extract), the converter and Part 1 again. Part 4 merges the sequence lists of the normal and phased samples for alignment and phylogenetic analyses.](img/captus_workflow.png)

Captus assembles all reads of a sample together, while HybPiper sorts reads into loci first. HybPhaser needs reads sorted by locus, so the converter maps each sample's reads to the sequences Captus extracted and sorts them by locus. Everything after the converter is HybPhaser as usual.

## Installation

Get the scripts:

```bash
git clone https://github.com/dfmoralesb/HybPhaser_for_CAPTUS.git
HP=$PWD/HybPhaser_for_CAPTUS
```

The commands below use `$HP` for this folder. Set it again in each new terminal.

Make one conda environment for Captus, the converter and HybPhaser, and activate it:

```bash
conda create -n hybphaser_captus -c bioconda -c conda-forge captus bbmap=39.26 salmon=1.10.3 mafft=7.526 bwa samtools "bcftools>=1.20" r-base r-ape r-seqinr r-stringr
conda activate hybphaser_captus
```

About the versions:

- `captus` has no version, so conda installs the latest Captus release. This fork was tested with Captus 1.6.6. After updating Captus, check the converter's summary line for each sample.
- `bbmap=39.26 salmon=1.10.3 mafft=7.526` are the versions the [Captus README](https://github.com/edgardomortiz/Captus#installation) recommends. If Captus recommends other versions later, use those. MAFFT is only used by `captus_assembly align`, which this workflow does not need.
- Do not use BBMap 40: `captus_assembly clean` fails with BBMap 40.07, and with BBMap 40.05, BBSplit sometimes stalled while building its index (in 4 of 12 runs, against none of 16 with BBMap 39.26).
- Captus 1.6.6 cannot use salmon 2: `assemble` then skips contig depth estimation without stopping, and the assemblies change. Captus has fixed this on GitHub, but on 22 December 2026 the fix was not yet in a release. This fork never runs salmon itself, and it was also tested with Captus from GitHub and salmon 2.14.0, so salmon 2 can be used once a Captus release supports it.
- `"bcftools>=1.20"` is for HybPhaser: without it, conda installed bcftools 1.5, which does not run (missing `libcrypto.so.1.0.0`).

The shell scripts need GNU `sed` and bash 4.3 or later, as in the original HybPhaser, so run them on Linux. The R scripts and the converter (Python 3.6 or later) should also work on macOS, but everything was tested on Linux only (the macOS code in `1c` was tested by simulating macOS).

<details>
<summary>Tested versions</summary>

The walkthrough below was run as written on 22 December 2026, on the HybPiper test dataset, in an environment made with the command above. It installed Captus 1.6.6, BBMap 39.26, salmon 1.10.3, MAFFT 7.526, MEGAHIT 1.2.10, FastQC 0.13.0, bwa 0.7.19, samtools 1.24, bcftools 1.25, R 4.4.1 (ape 5.8-1, seqinr 4.2-44, stringr 1.6.0), Java 23.0.1 and Python 3.14.8. It was also run with BBMap 39.01 in place of 39.26, with nearly the same results.

Earlier tests also used Captus from GitHub (commit `76e6c07`, which reports `v1.6.6b`) with salmon 2.14.0; BBMap 38.96 and 40.07 for HybPhaser; samtools and bcftools 1.25; R 4.5.3; and Python 3.14.

</details>

## Walkthrough

Run all commands from one project folder, with the `hybphaser_captus` environment active. The paths in `config.txt` are then relative to that folder (absolute paths work too). The walkthrough uses this layout:

```
my_project/
├── raw_reads/              SAMPLE_R1.fq.gz and SAMPLE_R2.fq.gz for each sample
├── targets.fasta           target file, names like Taxon-locus
├── config.txt              HybPhaser settings for the normal samples
├── config_phased.txt       HybPhaser settings for the phased samples (steps 6 and 7)
├── 01_clean_reads/         Captus clean
├── 02_assemblies/          Captus assemble
├── 03_extractions/         Captus extract
├── 04_captus4hybphaser/    converter output, used by HybPhaser as the "HybPiper folder"
├── 05_hybphaser/           HybPhaser Part 1
├── 06_clade_association/   HybPhaser Part 2
├── 07_phasing/             HybPhaser Part 3, with the phased reads in phased_reads/
├── 08_phased/              phased samples: Captus, converter and Part 1
└── 09_merged/              HybPhaser Part 4
```

The sample names in the examples are from the test data of this fork: HybPiper's test dataset with synthetic hybrids (see [Tests](FIXES.md#tests)).

**Input names.** Captus takes the sample name from the text before `_R1` in the read file names, so `BAL01_R1.fq.gz` and `BAL01_R2.fq.gz` are sample `BAL01`. Target names must have the form `Taxon-locus` (for example `Artocarpus-gene001`): Captus and HybPhaser both take the locus name from the text after the last `-`.

### 1. Captus

```bash
captus_assembly clean    -r raw_reads      -o 01_clean_reads
captus_assembly assemble -r 01_clean_reads -o 02_assemblies
captus_assembly extract  -a 02_assemblies  -o 03_extractions -n targets.fasta
```

Keep `extract`'s default `--max_paralogs -1`, which keeps all copies of each locus: the converter uses every copy to sort reads (see [How reads are assigned](#how-reads-are-assigned)). Other Captus options (threads, memory, other marker types) are described in the [Captus documentation](https://edgardomortiz.github.io/captus.docs/).

### 2. Converter

```bash
python $HP/captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o 04_captus4hybphaser --targets targets.fasta -t 4
```

For each sample, the converter prints the loci found and the share of read pairs it assigned to them. It also writes `04_captus4hybphaser/namelist.txt`, the sample list for HybPhaser, and per-locus numbers in `SAMPLE/captus_to_hybphaser_stats.tsv`. To convert many samples at the same time, see [Running samples in parallel](#running-samples-in-parallel).

### 3. HybPhaser Part 1: SNP assessment

Generate the consensus sequences:

```bash
bash $HP/1_generate_consensus_sequences.sh -i -p 04_captus4hybphaser -n 04_captus4hybphaser/namelist.txt -o 05_hybphaser -t 4
```

**Normal or intron (`-i`) mode.** With `-i`, HybPhaser maps the reads to Captus's genes with introns and flanks (`NUC_genes_flanked.fna`). Without `-i`, it maps them to the coding sequences only (`NUC_coding_NT.fna`). Introns and flanks give more sequence, more SNPs and more mapped reads, so more information to detect and phase hybrids, and this walkthrough uses `-i` throughout. Exon-only sequences are easier to align across distant taxa. The two modes write to different folders in `05_hybphaser/01_data`, so you can run both. But `1a` to `1c` write to the same output folders in both modes, so give the second mode its own subset name. For example, for exons only, run the command above without `-i`, and set `intronerated_contig = "no"` and `name_for_dataset_optimization_subset = "exons"` in a copy of `config.txt`.

Copy the config file into the project folder:

```bash
cp $HP/config.txt config.txt
```

Then set these lines in `config.txt`. `intronerated_contig` must match the mode you ran (`"yes"` for `-i`).

```r
path_to_output_folder = "05_hybphaser"
fasta_file_with_targets = "targets.fasta"
targets_file_format = "DNA"
path_to_namelist = "04_captus4hybphaser/namelist.txt"
intronerated_contig = "yes"
```

Run the three R scripts:

```bash
Rscript -e "config_file='config.txt'; source('$HP/1a_count_snps.R')"
Rscript -e "config_file='config.txt'; source('$HP/1b_assess_dataset.R')"
Rscript -e "config_file='config.txt'; source('$HP/1c_generate_sequence_lists.R')"
```

In RStudio, you can instead run the parts from `$HP/HybPhaser_Main_script.R`. It sources the scripts from the working directory, so set the working directory to `$HP`, set `config_file` to the full path of your `config.txt`, and use full paths in `config.txt`.

Check the results:

- `05_hybphaser/02_assessment/4_Summary_table.csv` and `3_LH_vs_AD.png`: locus heterozygosity and allele divergence for each sample. Hybrids are expected to have high values of both.
- `05_hybphaser/03_sequence_lists/`: sequences per locus (`loci_consensus`, `loci_contigs`), to align for a phylogeny, and per sample (`samples_consensus`, `samples_contigs`), used as references in Parts 2 and 3.

To remove samples, loci or putative paralogs, copy `config.txt` (for example to `config_optimized.txt`) and set the thresholds there (see [section 1.3](#13-assessment-of-snps-and-dataset-optimization) of the original README). Also set `name_for_dataset_optimization_subset`, for example to `"optimized"`. Then run `1b` and `1c` again with that file; they write `02_assessment_optimized` and `03_sequence_lists_optimized`, and keep the first results. Keep `config.txt` itself unchanged for the next steps.

### 4. HybPhaser Part 2: clade association

Collect each sample's reads that were assigned to loci (recommended in [section 2.2](#22extraction-of-mapped-reads) of the original README):

```bash
bash $HP/2_extract_mapped_reads.sh -b 05_hybphaser -o 06_clade_association/mapped_reads -n 04_captus4hybphaser/namelist.txt
```

Choose samples that represent the main clades (see [section 2.1](#21selection-of-clade-references)) and list them in `06_clade_association/clade_references.csv`, with a short name for each:

```
sample,abbreviation
PNZ728,NZ728
PEG30,EG30
PNZ281,NZ281
```

Set these lines in `config.txt`:

```r
path_to_clade_association_folder = "06_clade_association"
csv_file_with_clade_reference_names = "06_clade_association/clade_references.csv"
path_to_reference_sequences = "05_hybphaser/03_sequence_lists/samples_consensus"
path_to_read_files_cladeassociation = "06_clade_association/mapped_reads"
read_type_cladeassociation = "single-end"
```

`read_type_cladeassociation` is `"single-end"` because the mapped reads are in one file per sample. Then run:

```bash
Rscript -e "config_file='config.txt'; source('$HP/2a_prepare_bbsplit_script.R')"
bash 06_clade_association/run_bbsplit4clade_association.sh
Rscript -e "config_file='config.txt'; source('$HP/2b_collate_bbsplit_results.R')"
```

BBSplit writes its index to `ref/` in the project folder; you can delete it afterwards. The proportion of each sample's reads that map to each clade is in `06_clade_association/Table_clade_association.csv`. Hybrids have a large share of reads from more than one clade.

### 5. HybPhaser Part 3: phasing

Choose the samples to phase and their parental references (see [section 3.1](#31-selection-of-accessions-for-phasing)), and list them in `07_phasing/phasing_prep.csv`:

```
sample,ref1,abb1,ref2,abb2
BAL09,PEG30,EG30,PNZ281,NZ281
```

Set these lines in `config.txt`. They are in the Part 3 section of the file:

```r
path_to_phasing_folder = "07_phasing"
csv_file_with_phasing_prep_info = "07_phasing/phasing_prep.csv"
path_to_read_files_phasing = "01_clean_reads"
read_type_4phasing = "paired-end"
ID_read_pair1 = "_R1.fq.gz"
ID_read_pair2 = "_R2.fq.gz"
reference_sequence_folder = "05_hybphaser/03_sequence_lists/samples_consensus"
split_phased_read_pairs = "yes"
```

- `ID_read_pair1` and `ID_read_pair2` are the endings of the cleaned read files. Captus keeps the names of the raw read files, so use the same endings as in `raw_reads/`. These two lines appear in both the Part 2 and the Part 3 sections of `config.txt`; the Part 3 values are the ones used.
- `split_phased_read_pairs = "yes"` writes the phased reads as `_R1` and `_R2` files, which Captus needs.
- `reference_sequence_folder`: each reference must keep all its loci. A reference that lacks a locus gets none of that locus's reads, so they all go to the other parent. In a test, removing two outlier loci from one parent's reference left only 76% correct reads in the other parent's file, against 94% with complete references. The sequence lists from step 3 with the default settings are complete. Do not use a subset made with `remove_outlier_loci_for_each_sample = "yes"`, or one with loci removed for all samples. With the fixes in this fork, per-sample outliers are also removed in `-i` mode and for samples with a single outlier, so this happens more often than with the original HybPhaser.

Then run:

```bash
Rscript -e "config_file='config.txt'; source('$HP/3a_prepare_phasing_script.R')"
bash 07_phasing/run_bbsplit4phasing.sh
Rscript -e "config_file='config.txt'; source('$HP/3b_collate_phasing_stats.R')"
```

The phased reads are in `07_phasing/phased_reads/`, named `SAMPLE_to_REF_R1.fastq.gz` and `SAMPLE_to_REF_R2.fastq.gz`, where `REF` is the reference's short name from `phasing_prep.csv` (for example `BAL09_to_EG30_R1.fastq.gz`), and the proportion of reads assigned to each reference is in `07_phasing/Table_phasing_stats.csv`.

### 6. Phased samples through Captus and Part 1

The phased reads are processed like the normal samples, minus the cleaning (they are already clean). Captus names each phased sample `SAMPLE_to_REF`.

```bash
captus_assembly assemble -r 07_phasing/phased_reads -o 08_phased/02_assemblies
captus_assembly extract  -a 08_phased/02_assemblies -o 08_phased/03_extractions -n targets.fasta
python $HP/captus_to_hybphaser.py -e 08_phased/03_extractions -r 07_phasing/phased_reads -o 08_phased/04_captus4hybphaser --targets targets.fasta -t 4
bash $HP/1_generate_consensus_sequences.sh -i -p 08_phased/04_captus4hybphaser -n 08_phased/04_captus4hybphaser/namelist.txt -o 08_phased/05_hybphaser -t 4
cp config.txt config_phased.txt
```

Set these lines in `config_phased.txt`:

```r
path_to_output_folder = "08_phased/05_hybphaser"
path_to_namelist = "08_phased/04_captus4hybphaser/namelist.txt"
```

Then run:

```bash
Rscript -e "config_file='config_phased.txt'; source('$HP/1a_count_snps.R')"
Rscript -e "config_file='config_phased.txt'; source('$HP/1b_assess_dataset.R')"
Rscript -e "config_file='config_phased.txt'; source('$HP/1c_generate_sequence_lists.R')"
```

### 7. HybPhaser Part 4: merge

Set these lines in `config_phased.txt`:

```r
path_to_sequence_lists_normal = "05_hybphaser/03_sequence_lists/loci_consensus"
path_to_sequence_lists_phased = "08_phased/05_hybphaser/03_sequence_lists/loci_consensus"
path_of_sequence_lists_output = "09_merged/loci_consensus"
path_to_namelist_normal = "04_captus4hybphaser/namelist.txt"
path_to_namelist_phased = "08_phased/04_captus4hybphaser/namelist.txt"
```

Then run:

```bash
Rscript -e "config_file='config_phased.txt'; source('$HP/4_merge_sequence_lists.R')"
```

`09_merged/loci_consensus/` has one file per locus with the phased samples in place of the original hybrids (`exchange_phased_with_not_phased_samples = "yes"`, the default). These are ready for alignment and phylogenetic analyses. Options for subsets of samples or loci are in [section 4](#4-merging-phased-with-normal-sequences) of the original README.

### Running samples in parallel

The converter handles one sample at a time. To convert several samples at the same time, give one sample per job with `-s`, for example with GNU Parallel, then run the converter once more without `-s`. That last run skips the samples already converted and writes `namelist.txt`. GNU Parallel can be installed with `conda install -n hybphaser_captus -c conda-forge parallel`.

```bash
ls -d 03_extractions/*__captus-ext | xargs -n 1 basename | sed 's/__captus-ext$//' > samples.txt
parallel -j 4 python $HP/captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o 04_captus4hybphaser -t 2 -s {} :::: samples.txt
python $HP/captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o 04_captus4hybphaser
```

## Converter reference

### Input

- **Captus extractions** (`-e`): the `extract` output folder, with one `SAMPLE__captus-ext` folder per sample. The converter reads `01_coding_NUC/` (default) or `04_misc_DNA/` (`-m DNA`).
- **Reads** (`-r`): the reads Captus assembled, usually `01_clean_reads`. Files are matched to samples by name: `SAMPLE_R1` and `SAMPLE_R2`, followed by `.` or `_` (for example `SAMPLE_R1.fq.gz` or `SAMPLE_R1_001.fastq.gz`). A sample with no `_R2` file is treated as single-end.
- **Targets** (`--targets`, optional): the target file used by HybPhaser. The converter then warns about Captus loci whose names HybPhaser will not find in it.

### Options

| Option | Default | Description |
|---|---|---|
| `-e`, `--extractions` | required | Captus `extract` output folder |
| `-r`, `--reads` | required | folder with the reads Captus assembled |
| `-o`, `--out` | required | output folder, used as `-p` for `1_generate_consensus_sequences.sh` |
| `-n`, `--namelist` | all samples | file with sample names, one per line |
| `-s`, `--sample` | | one or more sample names; with `-s`, no `namelist.txt` is written |
| `-m`, `--marker` | `NUC` | `NUC` for Captus's nuclear protein-coding markers, `DNA` for miscellaneous DNA markers |
| `--intron_seq` | `flanked` | sequence used in HybPhaser's `-i` mode: genes with flanks (`flanked`, closest to HybPiper) or without (`unflanked`) |
| `--targets` | | target file, to check locus names |
| `-t`, `--threads` | 4 | threads for `bwa mem` |
| `--overwrite` | off | convert samples again; without it, converted samples are skipped |

The converter needs `bwa` in the PATH. It exits with status 1 if any sample was skipped.

### Output

For each sample, the converter writes:

| File | Content |
|---|---|
| `SAMPLE/LOCUS/SAMPLE/sequences/FNA/LOCUS.FNA` | Captus best hit (`__00`), from `NUC_coding_NT.fna` |
| `SAMPLE/LOCUS/SAMPLE/sequences/intron/LOCUS_supercontig.fasta` | Best hit, from `NUC_genes_flanked.fna` (used with `-i`) |
| `SAMPLE/LOCUS/LOCUS_interleaved.fasta` | Read pairs assigned to the locus (`LOCUS_unpaired.fasta` for single-end reads) |
| `SAMPLE/genes_with_seqs.txt` | Loci found for the sample |
| `SAMPLE/captus_to_hybphaser_stats.tsv` | Copies, lengths and assigned reads for each locus |

It also writes `namelist.txt` with the converted samples, unless `-s` is used. With `-m DNA`, the files come from `DNA_matches.fna` and `DNA_matches_flanked.fna`.

### How reads are assigned

HybPiper sorts reads into loci before assembling, but Captus assembles all reads together. The converter maps all of a sample's reads (BWA-MEM) to every copy Captus extracted for every locus. A pair goes to a locus when either read maps to any of its copies, which is the rule HybPiper uses with its targets. HybPhaser then maps those reads to the best hit, as it does with HybPiper's main sequence.

Using all copies matters. When the two parental alleles of a hybrid are assembled as separate copies, each read maps best to its own copy. Keeping only the reads that map best to `__00` then hides the heterozygosity. In tests, the most divergent synthetic hybrids looked like non-hybrids that way.

**Supercontig.** HybPiper builds its supercontigs from whole SPAdes contigs (flanks included, joined with 10 Ns), so they correspond to Captus's flanked genes. Use `--intron_seq unflanked` for `NUC_genes.fna`.

## Troubleshooting

**`captus_assembly clean` stops with `FileNotFoundError: ... .stdout1.log`.** BBDuk from BBMap 40.07 rejects an argument Captus passes. Install BBMap 39.26 (`conda install -n hybphaser_captus -c bioconda -c conda-forge bbmap=39.26`).

**`captus_assembly clean` ends with `KeyError: 'after'` while generating the QC report.** FastQC is missing, and Falco 2 failed in its place. The cleaned reads are complete, so you can go on. To get the report, install FastQC (`conda install -n hybphaser_captus -c bioconda -c conda-forge fastqc`).

**The `assemble` log says `FAILED depth estimation (Salmon output not found)` for every sample.** Captus 1.6.6 cannot run salmon 2. It goes on without depth estimation, which changes the assemblies. Install salmon 1.10.3 (`conda install -n hybphaser_captus -c bioconda -c conda-forge salmon=1.10.3`) and run `assemble` again with `--overwrite`, or use Captus from GitHub.

**The converter says `SKIPPED, no SAMPLE_R1 reads in 01_clean_reads`.** No read file for that sample matches `SAMPLE_R1.` or `SAMPLE_R1_` in the `-r` folder. Check that `-r` is the folder Captus assembled from and that the sample names match.

**The converter says `WARNING, N Captus loci are not in the target file`.** HybPhaser takes the locus name from the text after the last `-` in each target name, so those loci are ignored. Check the target names (see [Input names](#walkthrough)).

**The converter says `WARNING: no Captus extraction for N sample(s)`.** A name in the namelist or in `-s` has no `SAMPLE__captus-ext` folder in `-e`.

**`1_generate_consensus_sequences.sh` says `!!! Could not find HybPiper output files for SAMPLE`.** `-p` must be the converter's output folder, and the names in `-n` must be folders in it.

**`1_generate_consensus_sequences.sh` stops with `ERROR: bcftools is in PATH but does not run`.** Usually bcftools 1.5 from conda. Install a recent one: `conda install -n hybphaser_captus -c bioconda -c conda-forge "bcftools>=1.20"`.

**`-b` in `1_generate_consensus_sequences.sh` takes a value.** `-b -s NAME` uses `-s` as the value of `-b`, and the sample is lost. Use `-b yes`.

**BBSplit stops at `Indexing threads started for block 0-1` and never goes on.** This happened at random with BBMap 40.05. Stop it, install BBMap 39.26 (see the first item above), and run the script again.

**`07_phasing/run_bbsplit4phasing.sh` contains `in=NA`.** The read files were not found: `ID_read_pair1` and `ID_read_pair2` in the Part 3 section of `config.txt` must match the endings of the files in `path_to_read_files_phasing`.

**Phased reads are assigned to the wrong parent too often.** Check that the references in `reference_sequence_folder` have all their loci (see [step 5](#5-hybphaser-part-3-phasing)).

**Single-end reads.** Phasing single-end reads writes `SAMPLE_to_REF.fastq` files, without `_R1`. Rename them to `SAMPLE_to_REF_R1.fastq` before running Captus and the converter on them. This case was not tested.

## Fixes and tests

This fork fixes ten problems in the original HybPhaser. In short:

- SNP counting (`1a`): Ns were counted as sequence and each W site was counted three times.
- Outlier removal (`1b`, `1c`): per-sample outlier loci stayed in the tables, statistics and sequence lists.
- Sequence lists (`1c`): `loci_contigs` files mixed sequences of different samples, files of removed samples were left behind, and the script stopped on macOS and Windows.
- Consensus sequences (`1_generate_consensus_sequences.sh`): a tool that does not run gave empty files without any message, and `-i` sequences had no locus names. The single-core version did not run at all.
- Phasing (`3a`): one BBSplit index was shared by all samples, which fails with BBMap 40.07.

[FIXES.md](FIXES.md) describes each fix in detail: the problem, its effect, the code change, how it was checked and what is affected. It also lists what was left unchanged and the tests of the converter and of the whole workflow.

## Citation

If you use this fork, please cite HybPhaser and Captus:

- Nauheimer, L., N. Weigner, E. Joyce, D. Crayn, C. Clarke, and K. Nargar. 2021. HybPhaser: A workflow for the detection and phasing of hybrids in target capture data sets. *Applications in Plant Sciences* 9(7): e11441. https://doi.org/10.1002/aps3.11441
- Ortiz, E. M., A. Höwener, G. Shigita, M. Raza, O. Maurin, A. Zuntini, F. Forest, W. J. Baker, and H. Schaefer. 2026. A novel phylogenomics pipeline reveals extensive topological conflict in the evolution of the angiosperm order Cucurbitales. *Systematic Biology* syag046. https://doi.org/10.1093/sysbio/syag046

---

New scripts were edited/improved/written with help of Claude Opus 5.5 Extra (Anthropic).

---

*The original HybPhaser README follows, unchanged.*

# HybPhaser

**Version 2.0** -- this version is a major update from the version 1.2. It contains changes in regards to file generation and output. The workflos should be faster and easier to use. In addition, a number of bugs have been removed. 

HybPhaser was developed to deal with hybrids (and polyploids) in target capture datasets. 

It detects hybrids by measuring heterozygosity in the dataset and phase hybrid accessions by separating reads according to similarity with selected taxa that represent parental clades. 

HybPhaser is built as an extension to the assembly pipeline [HybPiper](https://github.com/mossmatters/HybPiper). Check also the new and improved [HybPiper 2](https://hackmd.io/@mossmatters/rkuBTSH-q)!

A preprint of the submitted manuscript describing the application of HybPhaser is available at [bioRxiv]( https://www.biorxiv.org/content/10.1101/2020.10.27.354589v2)


## Installation

HybPhaser Installation

HybPhaser scripts can be downloaded from [GitHub](https://github.com/larsnauheimer/HybPhaser)

Software dependencies

    R (v4.0)
    R-packages:
        ape (v5.4)
        seqinR (v4.2)
        stringR (v1.4)
    BWA (v0.0.17)
    SAMtools (v1.9)
    Bcftools (v1.9)
    BBSplit (BBMap v38.87)
    HybPiper (v1.3.1-2.08)

## Data Preparation

Prior to run HybPhaser, sequence assembly has to be performed using HybPiper ([Johnson et al. 2016](https://bsapubs.onlinelibrary.wiley.com/doi/abs/10.3732/apps.1600016)). How to use HybPiper is well-explained in the [HybPiper-Wiki](https://github.com/mossmatters/HybPiper/wiki).

HybPiper requires the sequence reads and a fasta file with the target sequences. In short, HybPiper pre-selects reads that match to a target gene using BWA or BLAST and then performs a de novo assembly using Spades of the pre-selected read files. Extronerate is then used to extract and concatenate exon regions to generate gene sequences. Optionally intronerate can be used to recover any available intron regions and concatenate these with the exons to generate intronerated contigs. 

The output of HybPiper is written in one folder per sample, output regards to single genes is written in subfolders, one per gene. HybPhaser requires several of the output files of HybPiper for further analyses. For each sample, HybPhaser requires the compiled sequences for each gene and the selected reads that mapped to each gene. The 'cleanup.py' script of HybPiper removes only SPAdes assembly files and can be used before running HybPhaser.


### How to use HybPhaser

HybPhaser consists of two bash scripts and several R scripts that can be executed from the main script in R-studio or in R directly.
All variables necessary to run the scripts have to be set in the configuration file 'config.txt'. The path to the configuration file can be adjusted in the main script of set in R or in R directly using the line `config_file \<- "/path/to/config.txt"`.


**Data preparation**

1. sequence assembly in HybPiper

**SNPs assessment**

2. generate consensus sequences (bash)
3. set variables in config.txt
4. run scripts for part 1 in main script (R)
5. perform alignments and phylogenetic analyses

**Clade association**

6. extract mapped reads (bash, optional)
7. set variables in config.txt
8. run scripts for part 2  (R)

**Phasing**

9. set variables in config.txt
10. run scripts for part 3 (R)

**Merge datasets**

11. set variables in config.txt
12. run scripts for part 4 (R)
13. perform alignments and phylogenetic analyses


# 1. SNP assessment

The detection of hybrids (and putative paralogous genes) relies on the assessment of SNPs, which is performed in several steps. 

Firstly, consensus sequences have to be generated by re-mapping the sequence reads using the _denovo_ assembled sequences from HybPiper as references (from here on called 'contigs', even though they might be stitched supercontigs). This is performed using the command line script "1_generate_consensus_sequences.sh". Consensus sequences contain ambiguity codes for heterozygous sites (SNPs) and thus contains the information on the heterozygosity of the dataset. This information of SNPs as well as recovered sequence length for each gene is collected using R to generate tables and graphs for further assessment. The information on recovered data per sample and gene can be used to remove samples or loci with poor data output to reduce missing data in the dataset. The information on SNPs per sample and gene can be used to remove putative paralogs and detect hybrid accessions. Summary tables and graphs allow assessment of the data and the config file allows setting of thresholds for dataset optimization. Various subsets can be named and resulting assessment tables and graphs are saved in different subfolder according to subset names. Finally, sequence lists are generated per locus or per sample and for contigs or for consensus sequences.


## 1.1.	Consensus sequence generation

Consensus sequences summarize the information of assembled sequence reads and can contain ambiguity characters where reads differ. Differences in sequence reads can occur through divergent alleles, paralogous genes, sequencing errors, or contamination. The generation of consensus sequences allows to measure and assess the occurrence of heterozygous sites across the dataset and to identify hybrid taxa as well as paralogous genes. 
To generate consensus sequences, HybPhaser requires from the HybPiper output for each sample and each gene the reads mapped to the particular gene and the _denovo_ assembled contig. These files are collected and saved under (01_data) in subfolders for each sample. 
When paired-end reads were used for the assembly, HybPiper separates mapped reads into two files, "gene_interleaved.fastq" for reads with pairs and "gene_unpaired.fastq" for reads without pairs. HybPhaser combines those files into one file "gene_combined.fasta".
Finally, HybPhaser maps for each gene the mapped reads to the _denovo_ contig and generates a consensus sequence that contains ambiguity codes where divergent reads occur. To prevent sequencing errors to be coded as ambiguity codes, variants are only called when there is a coverage of at least 10, a variant occurring at least 4 times and in at least 15% of the reads (parameters for variant calling can be adjusted). 
Since version 2.1, this script runs the process parallel on all available cores. This speeds up the process a lot, but might impact the use of the computer for other applications. There is an alternative script available that uses only a single core. 

The bash script **1_generate_consensus_sequences.sh** is executed in the terminal (command line). 

Input: _denovo_ contigs (HybPiper), reads mapped to each locus (HybPiper)

Output: Collected mapped reads and contigs from HybPiper for each sample and gene, generated consensus sequences and processing files for mapping and variant calling (.bam, .vcf.gz)

**1_generate_consensus_sequences.sh**
      
**Options:**
- `-s`  \<Name of sample\> (only required when not providing a namelist)
- `-n` 	\<Namelist.txt\> (txt file with sample names, one per line)
- `-p`  \<Path to HybPiper results folder\> Default is current folder.
- `-o`  \<Path to output folder\>  (will be created, if it doesn’t exist). Default is ../HybPhaser
- `-i`  'intronerated': If set, intronerate_supercontigs are used in addition to normal contigs. 
- `-c`  'clean-up': If set, reads and mapping files are removed (.bam, .vcf.gz)
- `-d`  \<value\> Minimum coverage on site to be regarded for assigning ambiguity code. If read depth on that site is lower than chosen value, the site is not used for ambiguity code but the most frequent base is returned. Default is 10.
- `-f`  \<value\> Minimum allele frequency regarded for assigning ambiguity code. If the alternative allele is less frequent than the chosen value, it is not included in ambiguity coding. Default is 0.15.
- `-a`  \<value\> Minimum count of alleles to be regarded for assigning ambiguity code. If the alternative allele occurs less often than the chosen value, it is not included in ambiguity coding. Default is 4.

Example
 
`1_generate_consensus_sequences.sh -n namelist.txt -p hybpiper_output_folder -o hybphaser_output_folder -t 4 `


*Note: The default setting for variance calling is set to prevent low quality assemblies to result in false positives (SNPs due to contamination or sequencing errors). If the coverage is low (e.g. due to poor sequencing recovery), SNPs will not be called and the proportion of heterozygous sites will be reported lower than it actually is. 
The setting of minimum allele frequency of 15% to be recorded as SNP is used to prevent contaminations resulting in wrong SNP count, but can underestimate real allele divergence in highly polyploid accessions.*


## 1.2. Assessment of consensus sequences (SNPs count) 

The R script **1a_count_snps.R** is used to generate a table with the proportions of SNPs in each locus and sample as well as a table with recovered sequence length. Ambiguity characters that code for 3 different nucleotides are weighted twice of the ones coding for 2 different nucleotides. 

The script requires several variables to be set in the configuration script **config.txt**: 
- `path_to_output_folder`:  set path for HybPhaser output folder (`"/path/to/hybphaser_output_folder/"`)
- `fasta_file_with_targets`: direct to the file with target sequences (baits) (`"/path/to/target_file.fasta"`)
- `target_file_format` : set whether target file is in DNA  (`"DNA"`) or AA (`"AA"`) format
- `path_to_namelist`: direct to a file that contains all sample names (`"/path/to/namelist.txt"`)
- `intronerated_contig`: select whether HybPiper was run with intronerate to fetch the intronerated contigs (`"yes"`), or whether normal contigs should be used (`"no"`)


## 1.3. Assessment of SNPs and dataset optimization

The R script **1b_assess_dataset.R** generated tables and graphs to assess the dataset in regards of sequence length recovered and proportion of SNPs per sample and gene. Tables and graphs are saved in a subfolder (02_assessment) or when a subset name is chosen (02_assessment_subset-name). Different thresholds can be set in the configuration file and results saved under various subsets. 

- `name_for_dataset_optimization_subset` : set name for subset ('"_optimized"'), leave empty (`""`) for no subset 

**Missing data:**

HybPhaser graphs and summary statistics for missing data in samples and loci, as well as recovered sequence length for samples as proportion of the target sequence (or the longest target sequence, if multiple exist for a gene). Thresholds can be set to determine which samples are to be excluded from the dataset.

These variables can be configured in the configuration script:
- `remove_samples_with_less_than_this_propotion_of_loci_recovered`: set threshold for samples to be removed that have a low proportion of the number of loci recovered (e.g. `0.8` will only keep samples that have a sequence recovered for at least 80% of loci)

- `remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered`: set threshold for samples to be removed that have short sequence length recovered (as proportion of the target sequence length). (e.g. `0.6` will only keep samples that have on average 60% of the target sequence length recovered)

- `remove_loci_with_less_than_this_propotion_of_samples_recovered`: set threshold for loci to be removed that have a low proportion of the number of samples recovered (e.g. `0.8` will only keep loci that have a sequence recovered for at least 80% of samples)

- `remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered`: set threshold for loci to be removed that have short sequence length recovered (as proportion of the target sequence length). (e.g. `0.6` will only keep loci that have on average 60% of the target sequence length recovered)

**Putative paralogs:**

Genes with unusually high proportions of SNPs compared to other genes might have heterozygous sites due to the presence of paralogous genes or contamination. Recent paralogs might be restricted to a single species, while ancient paralogs can be shared across many taxa. Here loci can be removed from the dataset that have high proportion of SNPs across all samples as well as that are 'outlier' in a sample. 

These variables can be configured in the configuration script:
- `remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs`: set threshold to remove loci with high mean proportions of SNPs across all samples. (e.g. `0.02` will remove all loci with an average of 2% or SNPS across all samples, or "outliers" will remove all loci that have more than 1.5*IQR (interquartile range) above the 3rd quartile of mean SNPs) 
- `file_with_putative_paralogs_to_remove_for_all_samples`: alternatively all loci listed in a text file can be removed (e.g. when using a subset of the data and the same paralogs from another analysis should be removed)
- `remove_outlier_loci_for_each_sample`: set whether outlier loci are to be removed per sample. (e.g. `"yes"` will remove for each samples loci that have a higher proportion of SNPs than 1.5*IQR (interquartile range) above the 3rd quartile.)


**Assessment of heterozygosity and allele divergence**

The generated summary table and graphs displaying the locus heterozygosity and allele divergence can be used to make assumptions in regards to hybrid samples. Hybrids are expected to have a high locus heterozygosity (\>80%) as well as a considerable allele divergence (\>1%). However, these values are relative and can vary depending on the dataset, sequencing quality, study group, and many other factors. They should be carefully evaluated. High allele divergence can indicate a large population with diverse allele variants or in hybrids it can be the divergence between the parental alleles and correlate to the divergence of the parental species. A low allele divergence can indicate low allele diversity, e.g. occurring in isolated populations.  

## 1.4. Sequence lists generation

The R script **1c_generate_sequence_lists.R** creates sequence lists for each locus and for each sample for contigs and consensus sequences with the selected thresholds for dataset optimization applied. If a subset is chosen (by setting a subset name), the sequence lists are written in a folder with the subset name. 

In total four folders are generated that contain the sequence lists in fasta format:
- loci_contig
- loci_consensus
- sample_contig
- sample_consensus

These sequence lists for loci can be aligned in order to perform phylogenetic analyses. 
The sequence lists for samples can be used for references in the clade association and phasing parts. 


# 2. Clade association

Hybrid accessions contain sequence reads from divergent parents, which can be phased, if the parents are sufficiently divergent. The clade association step of HybPhaser maps all reads onto multiple references representing divergent clades and thus identify hybrids with divergent parents. The software BBSplit (BBMap) is used to simultaneously map the reads to the multiple references and record the proportion of reads mapped unambiguously to each reference. 

All required variables are set in the configuration file **config.txt**. The R scripts will generate a command line script that executes the BBSplit analysis (2a) and summarize the resulting log files into tables (2b). 

## 2.1.	Selection of clade references

Based on a framework phylogeny (using the generated sequence lists), the user has to select suitable clade references. Ideally, clades should be selected that have similar phylogenetic distance across the phylogeny. Too many clades will result in less reads mapping unambiguously towards a single reference, and too few clades will result in accessions not mapping to any reference. 
Further accessions chosen to represent clades should have low locus heterozygosity and low allele divergence but high sequence recovery (number of loci sequenced and proportion of target sequence). 
A table (CSV format) listing the clade references as well as an abbreviated name needs to be generated by the user.


## 2.2.	Extraction of mapped reads

Read files vary in the proportion of reads that match the target sequences, which has impact on the proportion of reads mapping to the clade references. It is therefore recommended to only use reads for the clade association that mapped to the target sequences. The bash script **extract_mapped_reads.sh** generates read files for each sample that only contain reads that mapped to the target sequence file. For this, all files containing the mapped reads for each gene are concatenated and duplicated (reads with the same name and sequence) are removed. One can also select to remove all duplicated reads (reads with the same sequence, but can have different names). This might be useful when there is a high coverage, but might skew the results. The script generated new read files, which can be used for the clade association analysis. 

**2_extract_mapped_reads.sh [options]**

**Options:**

- `-b` \<path\> Base folder of either HybPhaser (contains '01_data/'), HybPiper (contains sample directories), or HybPiper-RBGV (contains '04_processed_gene_directories/'). Default is './'
- `-o` \<path\> Output folder to write read files into. Default is './mapped_reads/'
- `-n` \<path\> Namelist. Optional, if not set, all folders in samples directory are used as samples. 
- `-s` Set to remove duplicated sequences (not only sequences with duplicated names). 


## 2.3.	BBSplit script preparation / execution

The R script **2a_prepare_bbsplit_results.R** can be used to generate the executable command line files that run the clade association mapping. It can also execute the script in R.

Variables to be set in the configuration file **config.txt**: 
-	`path_to_clade_association_folder`: path to the clade association output folder (e.g. `"/path/to/hybphaser_output/04_clade_association/"`)
-	`csv_file_with_clade_reference_names`: set filename for the previously prepared text file with reference sample names (e.g. `"/path/to/hybphaser_output/04_clade_association/clade_references.csv"`)
-	`path_to_reference_sequences`: set folder that contains the sequences of samples to select the clade reference sequences (e.g. `"/path/to/hybphaser_output/03_sequence_lists/samples_consensus/"`)
-	`path_to_read_files_cladeassociation`: set folder that contains sequence read files (e.g. `"/path/to/hybphaser_output/mapped_reads/"`) 
-	`read_type_cladeassociation`: set whether reads are single or paired-end reads (e.g. `"single-end"`, if you use the mapped-only reads) 
-	`ID_read_pair1`: only required when reads are paired-end; set unique part of filename including the ending (e.g. `"_R1.fastq"`)
-	`ID_read_pair2`: similar to “ID_read_pair1”
-	`file_with_samples_included`: only needed if not all read files in selected folder should be used. set path to text file that contains a list of all samples included (e.g., `""`, or `"/path/to/list_with_samples.txt"`)
-	`path_to_bbmap`: set folder to bbmap binaries, if bbmap is not in your path variable
-	`no_of_threads`: set number of threads/cores to be used for BBSplit (default is `1`)
-	`run_clade_association_mapping_in_R`: select whether the script is run directly in R (`“yes”`) or whether to run it manually from command line using the generated script (`"no"`) 
-	`java_memory_usage_clade_association`: only needed when needed when java -Xmx error comes up. Should be max. 85% of physical memory (e.g. `"2G"` for 2 GB or `"512m"` for 512 MB)


## 2.4.	Collation of BBSplit results

The script **2b_collate_bbsplit_results.R** generates a summary table based on the BBSplit output files. It displays the proportions of reads from each sample mapping unambiguously to each of the clade references. This table is essential to select accessions that can be phased. 


## Notes
The proportions of associated reads vary with the references. If references are closely related, less reads are unambiguous for either, if they are too far apart reads may not map unambiguous at all. 

It can therefore be useful to run multiple clade association analyses with more or less clades, or with different references. 
It might also be advantageous to run first a wide scale association and then a fine-scale association. 


# 3. Phasing

Hybrids with reads associated to multiple clades can be phased accordingly into phased accessions that approximate the phased haplotype accessions. BBSplit has the option to map reads to multiple references and distribute reads to new files. Here it is used so reads that map unambiguously to a single reference are assigned to only the regarding read file, while reads that map ambiguously to multiple references are assigned to all read files. 


## Configure_3_Phasing.R
HybPhaser scripts are used to facilitate the application of BBSplit by generating an executable command line script and generates a summary table of the BBSplit results. All variables for the phasing are set in the configuration file **config.txt**. 


## 3.1. Selection of accessions for phasing

The selection of suitable accessions for the phasing step has to be done by the user based on the clade association. A table (CSV format) listing the accession to be phased as well as the relevant references needs to be generated by the user.
The file needs to be a comma separated file with the following header (columns): samples,ref1,abb1,ref2,abb2,ref3,abb3,...
-	samples is the sample name that should be phased
-	ref1 is the sample name of the 1st reference
-	abb1 is the abbreviation for the 1st reference
-	…


## 3.2. BBSplit phasing script preparation and execution
The script **3a_prepare_phasing_script.R** can be used to generate the command line script that executes the BBSplit phasing step, or it can be run inside the R script. 

**Variables to set in config.txt:**
-	`path_to_phasing_folder`: set folder for phasing output (e.g. `"path/to/hybphaser_output/05_phasing/"`)
-	`csv_file_with_phasing_prep_info`: set CSV file with accessions to phase and relevant references (e.g. `"path/to/hybphaser_output/05_phasing/phasing_prep.csv"`)
-	`path_to_read_files_phasing`: set path to read files that should be phased (e.g. `"/path/to/original_read_files"`)
-	`read_type_4phasing`: set whether reads are paired-end (`"paired-end"`) or single-end (`"single-end"`)
-	`ID_read_pair1`: if reads are paired-end, set unique part of filename including the ending (e.g. `"_R1.fastq"`)
-	`ID_read_pair2`: if reads are paired-end, set unique part of filename including the ending (e.g. `"_R2.fastq"`)
-	`reference_sequence_folder`: set folder for reference sequences (e.g. `".../03_sequence_lists/samples_consensus/"`)
-	`path_to_bbmap_executables`: set path to bbmap executables (if not in path)
-	`no_of_threads_phasing`: set number of maximum used threads/cores (default is `1`)
-	`run_bash_script_in_R`:  select whether the script is run directly in R (`“yes”`) or whether to run it manually from command line using the generated script (`"no"`) 
-	`java_memory_usage_phasing`: only needed when needed when java -Xmx error comes up. Should be max. 85% of physical memory (e.g. `"2G"` for 2 GB or `"512m"` for 512 MB)



## 3.3. Collation of BBSplit phasing results

The script **3b_collate_phasing_stats.R** generated a summary table that displays the proportion of reads that matched unambiguously to each of the references the accession was phased to. 
The ratio of reads mapped to different references can give insights into the ploidy level, e.g. a F1 hybrid between two parents should roughly have a 1:1 ratio of parental haplotypes, but a tetraploid might have a 3:1 ratio under certain circumstances.  

## 3.4. Assembly of phased accessions

The phased accessions should be assembled similar to the original accessions using HybPiper and HybPhaser (part1). In order to perform phylogenetic analyses on the combined dataset that contain the newly phased as well as the non-phased samples, both datasets have to be merged. 


# 4. Merging phased with normal sequences

The R script **4a_merge_sequence_lists.R** can be used to combine the phased with the normal sequence lists. By default all samples included in the sequence lists are used, but it is possible to generate sequence lists with subsets defined in text files listing accession or loci either to be included or excluded. 

**Variables to set in config.txt:**

-	`path_to_sequence_lists_normal`: set folder for sequence lists from the normal samples (e.g. `".../hybphaser_output/03_sequence_lists/loci_consensus/"`)
-	`path_to_sequence_lists_phased`: set folder for sequence lists from the phased samples (e.g. `".../hybphaser_output_phased/03_sequence_lists/loci_consensus/"`)
-	`path_of_sequence_lists_output`: set folder for output of merged sequence lists (e.g. `".../hybphaser_output_phased/03_sequence_lists_merged/loci_consensus/"`)

-	`path_to_namelist_normal`: set folder for namelist of normal samples (e.g. `".../hybpiper/01_namelist/namelist.txt"`)
-	`path_to_namelist_phased`: set folder for namelist of phased samples (e.g. `".../hybpiper_phased/01_namelist/namelist.txt"`)

-	`file_with_samples_included`: define subset by listing accession to include (`""` will include all)
-	`file_with_samples_excluded`: define subset by listing accession to exclude (`""` will exclude none)
-	`file_with_loci_included`: define subset by listing loci to include (`""` will include all)
-	`file_with_loci_excluded`: define subset by listing loci to exclude (`""` will exclude none)
-	`exchange_phased_with_not_phased_samples`: set whether the non-phased accessions of the phased samples will be exchanged (`"yes"`), or not (`"no"`). Default is `"yes"`.
-	`include_phased_seqlists_when_non_phased_locus_absent`: set to `"yes"`, if loci that are only in the phased list but not in the non-phased list should be included. Default is `"no"`.

The combined sequence lists are ready for alignment and phylogenetic analyses.
