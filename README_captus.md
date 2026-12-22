# Running HybPhaser on Captus output

HybPhaser was written for HybPiper output. This fork adds:

- `captus_to_hybphaser.py`, which writes Captus output in the HybPiper layout that HybPhaser reads. HybPhaser's logic is unchanged.
- Fixes to HybPhaser scripts. Each change is marked `# FIX (captus adaptation)`, and `git diff` against the upstream commit (`e3961b1`) shows all of them. Most also affect HybPiper input (see "Fixes" below).
- A config option, `split_phased_read_pairs`, so phased reads can go back through Captus.

Requirements: Captus; HybPhaser's own dependencies (bwa, samtools, bcftools, BBMap, R with ape, seqinr and stringr); Python 3.6 or later. The shell scripts need GNU `sed` and bash 4.3 or later, as in upstream HybPhaser, so run them on Linux. The R scripts also run on macOS.

BBMap version: `captus_assembly clean` failed with BBMap 40.07 (BBDuk rejects an argument Captus passes) and worked with 39.01. HybPhaser's phasing step works with both after the fix below.

## Workflow

```bash
HP=/path/to/HybPhaser_for_CAPTUS

# Captus as usual. Keep extract's default --max_paralogs -1 (all copies): reads are assigned using every copy
captus_assembly clean    -r raw_reads      -o 01_clean_reads
captus_assembly assemble -r 01_clean_reads -o 02_assemblies
captus_assembly extract  -a 02_assemblies  -o 03_extractions -n targets.fasta

# Convert (bwa runs with -t threads)
python $HP/captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o 04_captus4hybphaser \
    --targets targets.fasta -t 4

# HybPhaser part 1: the converted folder takes the place of the HybPiper folder
bash $HP/1_generate_consensus_sequences.sh    -p 04_captus4hybphaser -n 04_captus4hybphaser/namelist.txt -o 05_hybphaser -t 8
bash $HP/1_generate_consensus_sequences.sh -i -p 04_captus4hybphaser -n 04_captus4hybphaser/namelist.txt -o 05_hybphaser -t 8
```

Then run `1a`, `1b` and `1c` from R as usual. In `config.txt`, set `path_to_output_folder` to `05_hybphaser`, `fasta_file_with_targets` to the targets file given to Captus, and `path_to_namelist` to `04_captus4hybphaser/namelist.txt`.

Part 2 (clade association) is unchanged.

Part 3 (phasing): in `config.txt`, set the following:

- `path_to_read_files_phasing`: `01_clean_reads`.
- `ID_read_pair1` and `ID_read_pair2`: the suffixes of the cleaned files, e.g. `"_R1.fq.gz"` and `"_R2.fq.gz"`. Captus keeps the input file names.
- `split_phased_read_pairs`: `"yes"`.
- `reference_sequence_folder` (and `path_to_reference_sequences` for Part 2): use sample lists in which each reference keeps all its loci. For example, make a subset (`name_for_dataset_optimization_subset`) with `remove_outlier_loci_for_each_sample = "no"`. A reference that lacks a locus gets none of that locus's reads, so they all go to the other parent. In a test, removing two outlier loci from one parent's reference left only 76% correct reads in the other parent's file, against 94% with complete references. With the fixes below, per-sample outliers are also removed in `-i` mode and for samples with a single outlier, so this happens more often than with upstream HybPhaser.

Run `3a`, then the `run_bbsplit4phasing.sh` script it writes, then `3b`. The phased reads are then processed like the normal samples, minus the cleaning (they are already clean):

```bash
captus_assembly assemble -r 06_phasing/phased_reads -o 02_assemblies_phased
captus_assembly extract  -a 02_assemblies_phased -o 03_extractions_phased -n targets.fasta
python $HP/captus_to_hybphaser.py -e 03_extractions_phased -r 06_phasing/phased_reads -o 04_captus4hybphaser_phased -t 4
bash $HP/1_generate_consensus_sequences.sh -p 04_captus4hybphaser_phased -n 04_captus4hybphaser_phased/namelist.txt -o 05_hybphaser_phased -t 8
```

Then run `1a` to `1c` for `05_hybphaser_phased` and `4_merge_sequence_lists.R` as usual.

To convert samples in parallel, give one sample per job with `-s`, e.g. with GNU Parallel:

```bash
parallel -j 4 python $HP/captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o 04_captus4hybphaser -t 4 -s {} :::: namelist.txt
```

## How the converter works

For each sample, it writes the following:

| File | Content |
|---|---|
| `SAMPLE/LOCUS/SAMPLE/sequences/FNA/LOCUS.FNA` | Captus best hit (`__00`), `NUC_coding_NT.fna` |
| `SAMPLE/LOCUS/SAMPLE/sequences/intron/LOCUS_supercontig.fasta` | Best hit, `NUC_genes_flanked.fna` (used with `-i`) |
| `SAMPLE/LOCUS/LOCUS_interleaved.fasta` | Read pairs assigned to the locus (`_unpaired.fasta` for single-end reads) |
| `SAMPLE/genes_with_seqs.txt`, `SAMPLE/captus_to_hybphaser_stats.tsv` | Loci; copies, lengths and reads per locus |

**Reads.** HybPiper sorts reads into loci before assembling, but Captus assembles all reads together. The converter maps all of a sample's reads (BWA-MEM) to every copy Captus extracted for every locus. A pair goes to a locus when either read maps to any of its copies, which is the rule HybPiper uses with its targets. HybPhaser then maps those reads to the best hit, as it does with HybPiper's main sequence.

Using all copies matters. When the two parental alleles of a hybrid are assembled as separate copies, each read maps best to its own copy. Keeping only the reads that map best to `__00` then hides the heterozygosity. In tests, the most divergent synthetic hybrids looked like non-hybrids that way.

**Supercontig.** HybPiper builds its supercontigs from whole SPAdes contigs (flanks included, joined with 10 Ns), so they correspond to Captus's flanked genes. Use `--intron_seq unflanked` for `NUC_genes.fna`.

**Other options.**

- `-m DNA` uses Captus's miscellaneous DNA markers (`DNA_matches.fna` and `DNA_matches_flanked.fna`).
- `--targets` warns when Captus locus names would not match HybPhaser's (both take the text after the last `-`).
- Converted samples are skipped on a rerun unless `--overwrite` is given.

## Fixes

Each problem below was reproduced with the unmodified upstream scripts and checked as fixed on the same input. Most also affect HybPiper input.

| Script | Problem | Effect |
|---|---|---|
| `1a_count_snps.R` | `read.fasta()` returns lower case, so `gsub("N", ...)` never matched and Ns counted as sequence length. Lower-case `w` was in both ambiguity groups, so each W (A/T) site counted 3 times instead of once. | SNP proportions were too high, mainly from W: 14–17% overall on the test data, 12–19% per sample. **Compare values or thresholds from earlier runs with care.** |
| `1b_assess_dataset.R` | With `remove_outlier_loci_for_each_sample = "yes"`, a sample with exactly one outlier lost the locus name (matrix subsetting drops names). Outliers were never set to NA in the cleaned table, because values were compared with row names. | Outliers stayed in `0_Table_SNPs.csv`, allele divergence and heterozygosity. `nloci` and the allele divergence denominator are adjusted so each outlier counts once. |
| `1c_generate_sequence_lists.R` | A leftover `[3]` reformatted only the third `loci_contigs` file. Removing samples (header plus one line) then mixed sequences of different samples. | Corrupted `loci_contigs` in normal mode whenever sequences were removed from them (samples below a missing-data threshold, per-sample outliers, or samples in `01_data` but not in the namelist). `loci_consensus` and `-i` mode were not affected. |
| `1c_generate_sequence_lists.R` | `grep` on the list of outliers searched deparsed values, which hold no locus name when a sample has one outlier. | Single-outlier samples stayed in the locus lists (and, via `1b`, in the sample lists). |
| `1c_generate_sequence_lists.R` | Removing per-sample files of removed samples looked for `_contigs.fasta` (written as `_contig.fasta`) and missed `_intronerated_` names. | Those files stayed in `samples_contigs`, and in `samples_consensus` with `-i`. |
| `1c_generate_sequence_lists.R` | The non-Linux branch wrote `_contigs.fasta`, but later code opens `_contig.fasta`. Its `list.files()` patterns were unanchored. | On macOS or Windows, `1c` stopped whenever sequences had to be removed. It now gives the same output as the Linux branch. |
| `1_generate_consensus_sequences.sh` | All tool errors go to `/dev/null`. | A bcftools with a missing library gave 13/13 empty consensus files, exit 0 and no message. The script now stops at the start if bwa/BBMap, samtools or bcftools is missing or does not run. |
| `1_generate_consensus_sequences.sh` | HybPiper 2 supercontigs are named `>sample` only, so per-sample lists in `-i` mode had no locus names. | In `-i` mode, loci removed for all samples and per-sample outliers stayed in every per-sample list. `-gene` is now added, as for normal contigs. |
| `1_generate_consensus_sequences_single-core.sh` | A missing `fi` (the BBMap `if` block) was a syntax error, and `echo -e \n` (unquoted) appended a letter `n` to every intronerated contig. | The script did not run at all. It now gives the same files as the main script, with the same two changes as above. |
| `3a_prepare_phasing_script.R` | All samples share one BBSplit index (`./ref`). | BBMap 40.07 stops at the second sample when its references differ (38.96 and 39.01 rebuild the index correctly). Each sample now gets its own index folder, deleted after its run. `split_phased_read_pairs = "yes"` writes `_R1/_R2.fastq.gz`. |

### Not changed

- In `1_generate_consensus_sequences.sh`, `getopts` declares `b:`, so `-b` takes a value even though the help describes a flag: `-b -s NAME` uses `-s` as the value of `-b` and loses the sample. Use `-b yes`. This was left unchanged so existing commands keep working.
- A few places match sample names as substrings (e.g. single-end reads in `3a`), so names like `S1` and `S10` can be confused.

## Tests

The tests used HybPiper's test dataset (13 loci). Synthetic 1:1 hybrids were made by mixing reads of two samples (1.1–13.6% divergent); each parent was also run alone at the same depth.

- **Read assignment:** a separate `samtools`-based recomputation of the rule gave identical results on 3 samples. 97% of the read pairs HybPiper assigns to each locus are also assigned by the converter.
- **Full Captus workflow:** run from raw reads (clean, assemble, extract), the converter found Captus's cleaned reads by name, and assigned the same pairs as a run on raw reads to within 1%. `-m DNA` gave values close to `-m NUC`.
- **Agreement with HybPiper:** per-locus SNP proportions from Captus and HybPiper agree, r = 0.977 for CDS and 0.955 with introns (fixed scripts for both).
- **Phasing:** clade association recovered both parents of each hybrid. 92.4% of phased reads came from the correct parent. Phased CDS consensus sequences were within 0.01–0.11% of the true parent (0.54% for one).
- **Speed:** assigning reads takes about as long as `bwa mem` alone.

These tests are best cases: few loci, equal parental dosage, and the true parents as phasing references.

---

New scripts were edited/improved/written with help of Claude Opus 5.5 Extra (Anthropic).
