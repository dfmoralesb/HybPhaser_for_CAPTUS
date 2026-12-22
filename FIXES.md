# Fixes to HybPhaser in this fork

[Back to the README](README.md)

This fork changes seven HybPhaser files. The fork started from upstream commit `e3961b1` (HybPhaser 2.1). Every change is marked `# FIX (captus adaptation)` in the code. To see them all:

```bash
git diff e3961b1 -- '*.R' '*.sh' config.txt
grep -n "FIX (captus adaptation)" *.R *.sh
```

Each problem below was reproduced with the unmodified upstream scripts and checked as fixed on the same input. Most of them also affect HybPiper input, so they matter for HybPiper users too.

**Results change.** Fix 1 lowers SNP proportions, by 14–17% overall on the test data and by 12–19% per sample for allele divergence. Values and thresholds from runs with upstream HybPhaser cannot be compared directly with values from this fork.

## Summary

| # | Script | Problem | Who is affected |
|---|---|---|---|
| [1](#1-snp-counting-1a_count_snpsr) | `1a_count_snps.R` | Ns were counted as sequence, and each W site was counted 3 times | Everyone |
| [2](#2-per-sample-outliers-kept-1b_assess_datasetr) | `1b_assess_dataset.R` | Per-sample outlier loci stayed in the tables and statistics | `remove_outlier_loci_for_each_sample = "yes"` |
| [3](#3-mixed-sequences-in-loci_contigs-1c_generate_sequence_listsr) | `1c_generate_sequence_lists.R` | `loci_contigs` files mixed sequences of different samples | Normal mode, when sequences are removed |
| [4](#4-single-outlier-samples-kept-in-locus-lists-1c_generate_sequence_listsr) | `1c_generate_sequence_lists.R` | Samples with one outlier kept it in the locus lists | `remove_outlier_loci_for_each_sample = "yes"` |
| [5](#5-files-of-removed-samples-left-behind-1c_generate_sequence_listsr) | `1c_generate_sequence_lists.R` | Per-sample files of removed samples were not deleted | When samples are removed |
| [6](#6-1c-stopped-on-macos-and-windows-1c_generate_sequence_listsr) | `1c_generate_sequence_lists.R` | The non-Linux code stopped with an error | macOS and Windows |
| [7](#7-silent-empty-output-when-a-tool-does-not-run-1_generate_consensus_sequencessh) | `1_generate_consensus_sequences.sh` | A tool that does not run gave empty files without any message | Everyone |
| [8](#8-no-locus-names-in-intronerated-sequences-1_generate_consensus_sequencessh) | `1_generate_consensus_sequences.sh` | `-i` sequences had no locus names, so loci were not removed from per-sample lists | `-i` mode with HybPiper 2 or Captus |
| [9](#9-single-core-script-did-not-run-1_generate_consensus_sequences_single-coresh) | `1_generate_consensus_sequences_single-core.sh` | Syntax error; also added a letter `n` to sequences | Users of the single-core script |
| [10](#10-shared-bbsplit-index-3a_prepare_phasing_scriptr) | `3a_prepare_phasing_script.R` | One BBSplit index shared by all samples | BBMap 40 (seen with 40.07) |

Fixes 7 and 8 were also made in `1_generate_consensus_sequences_single-core.sh`.

The fork also adds one option, which is not a fix: `split_phased_read_pairs` in `config.txt` (default `"no"`, as upstream). With `"yes"`, `3a_prepare_phasing_script.R` writes paired-end phased reads as `SAMPLE_to_REF_R1.fastq.gz` and `SAMPLE_to_REF_R2.fastq.gz`, which Captus can read. With `"no"`, it writes one interleaved `SAMPLE_to_REF.fastq` per reference, as upstream.

## Details

### 1. SNP counting (`1a_count_snps.R`)

**Problem.** `read.fasta()` from seqinr returns sequences in lower case. So `gsub("N", ...)` never matched, and Ns were counted as sequence length. Also, lower-case `w` was in both groups of ambiguity codes, so each W (A/T) site counted 1 + 2 = 3 times instead of once.

**Effect.** SNP proportions were too high because of W: by 14–17% overall on the test data, and by 12–19% per sample for allele divergence. Counting Ns as sequence had the opposite effect (proportions too low), but changed values by less than 1% on the test data.

**Change.**

```r
# before
seq <- gsub("N|[?]|-","",fasta[[1]])
c(round(str_length(seq),0),(str_count(seq,"Y|K|R|S|M|y|k|r|s|m|w") + str_count(seq,"W|D|H|B|V|w|d|h|b|v")*2) )
# after: two-allele codes (RYKMSW) count 1, three-allele codes (BDHV) count 2
seq <- gsub("N|n|[?]|-","",fasta[[1]])
c(round(str_length(seq),0),(str_count(seq,"[RYKMSWrykmsw]") + str_count(seq,"[BDHVbdhv]")*2) )
```

**Check.** A 29-base sequence with 10 Ns, one W, one R and one B should give 19 bases and 4 SNPs. Upstream gives 29 bases and 6 SNPs; the fork gives 19 and 4.

### 2. Per-sample outliers kept (`1b_assess_dataset.R`)

**Problem.** With `remove_outlier_loci_for_each_sample = "yes"`, two things went wrong:

- When a sample had exactly one outlier, its locus name was lost, because subsetting a matrix to one value drops the names.
- Outliers were never set to NA in the cleaned table, because the outlier values were compared with row names (locus names).

**Effect.** Outlier loci stayed in `0_Table_SNPs.csv` and were used for allele divergence and locus heterozygosity in `4_Summary_table.csv`.

**Change.** The outlier rows are kept by name, and the table is matched on names:

```r
# before
outlier_loci_i <- tab_snps_cl2a_nozero[which(tab_snps_cl2a_nozero[,i] > threshold_i),i]
tab_snps_cl2b[which(rownames(tab_snps_cl2a) %in% outlier_loci_i),i] <- NA
# after
outlier_rows_i <- which(tab_snps_cl2a_nozero[,i] > threshold_i)
outlier_loci_i <- setNames(tab_snps_cl2a_nozero[outlier_rows_i,i], rownames(tab_snps_cl2a_nozero)[outlier_rows_i])
tab_snps_cl2b[which(rownames(tab_snps_cl2a) %in% names(outlier_loci_i)),i] <- NA
```

Because outliers are now NA, two lines in the summary were adjusted so each outlier counts once: `nloci` no longer subtracts the outliers a second time, and the allele divergence denominator leaves out the length of outlier loci.

**Check.** With upstream, outliers were still in the cleaned table. With the fork, none were, in both normal and `-i` mode.

### 3. Mixed sequences in `loci_contigs` (`1c_generate_sequence_lists.R`)

**Problem.** A leftover debugging line in the loop that unwraps the `loci_contigs` files replaced every file name with the third one:

```r
for(file in list.files(folder4seq_contig_loci, full.names = T)){
  file <- list.files(folder4seq_contig_loci, full.names = T)[3]   # removed in the fork
  ...
```

So only the third file was unwrapped. Later, sequences are removed by deleting a header and the one line after it, which assumes one line per sequence. In the other files that left parts of a removed sequence behind, joined to the next sample.

**Effect.** Corrupted `loci_contigs` files in normal mode whenever sequences were removed from them: samples below a missing-data threshold, per-sample outliers, or samples in `01_data` that are not in the namelist. `loci_consensus` and `-i` mode were not affected.

**Check.** On the test data, upstream wrote 12 corrupted sequences in `loci_contigs`; the fork wrote none.

### 4. Single-outlier samples kept in locus lists (`1c_generate_sequence_lists.R`)

**Problem.** To find which samples have a locus as outlier, `1c` ran `grep` on the list of outliers. `grep` on a list searches the deparsed values, which hold no locus name when a sample has one outlier (see fix 2).

**Change.**

```r
# before
if(length(grep(paste("\\b",locus,"\\b",sep=""),outloci_para_each)) >0 ){
  samples_to_remove <- c(samples_to_remove_4all, names(outloci_para_each[grep(paste("\\b",locus,"\\b",sep=""),outloci_para_each)]))
# after
samples_with_locus_outlier <- names(outloci_para_each)[vapply(outloci_para_each, function(x) locus %in% names(x), logical(1))]
if(length(samples_with_locus_outlier) >0 ){
  samples_to_remove <- c(samples_to_remove_4all, samples_with_locus_outlier)
```

**Effect.** Samples with a single outlier kept it in the locus lists, and (through fix 2) in the per-sample lists.

**Check.** With upstream, single-outlier samples stayed in the locus lists (4 cases on the test data in `-i` mode). With the fork, none did.

### 5. Files of removed samples left behind (`1c_generate_sequence_lists.R`)

**Problem.** Removing the per-sample files of removed samples looked for names ending in `_contigs.fasta`, but the files are written as `_contig.fasta`. It also missed the `_intronerated_` names.

**Change.**

```r
# before
gsub(".*/(.*)_consensus.fasta","\\1",sample_files_consensus)
gsub(".*/(.*)_contigs.fasta","\\1",sample_files_contig)
# after
gsub("(_intronerated)?_consensus.fasta$","",basename(sample_files_consensus))
gsub("(_intronerated)?_contigs?.fasta$","",basename(sample_files_contig))
```

**Effect.** Files of removed samples stayed in `samples_contigs`, and also in `samples_consensus` in `-i` mode.

### 6. `1c` stopped on macOS and Windows (`1c_generate_sequence_lists.R`)

**Problem.** `1c` has one code path for Linux and another for other systems. The non-Linux path wrote `_contigs.fasta` files, but later code opens `_contig.fasta`. Its `list.files()` patterns were also unanchored, so a locus named `4471` would also match `14471.fasta`.

**Change.** The non-Linux path now writes `_contig.fasta` and `_intronerated_contig.fasta`, and uses the patterns `^LOCUS\.fasta$` and `^LOCUS_intronerated\.fasta$`.

**Effect.** On macOS or Windows, `1c` stopped with `cannot open file '..._contig.fasta'` whenever sequences had to be removed.

**Check.** The non-Linux path was run on Linux by overriding `Sys.info()`. Upstream stopped with that error. The fork gave the same files as the Linux path, in both modes.

### 7. Silent empty output when a tool does not run (`1_generate_consensus_sequences.sh`)

**Problem.** The script sends all errors of bwa, BBMap, samtools and bcftools to `/dev/null`.

**Effect.** A bcftools with a missing library gave 13 of 13 empty consensus files, exit status 0 and no message.

**Change.** The script now checks at the start that the mapper (bwa, or `bbmap.sh` with `-b`), samtools and bcftools are in the PATH and that samtools and bcftools run. If not, it stops with `ERROR: bcftools is in PATH but does not run:` (or `not found in PATH`) and the tool's own error.

**Check.** The broken bcftools and a missing bwa were both caught. With working tools, all 13 consensus files were made, and the BBMap path (`-b yes`) gave the same output as upstream.

### 8. No locus names in intronerated sequences (`1_generate_consensus_sequences.sh`)

**Problem.** In normal mode the script renames sequences to `>sample-gene`. In `-i` mode it did not, and HybPiper 2 supercontigs are named `>sample` only. Captus output through the converter is the same.

**Effect.** `1c` finds loci in the per-sample lists by these names. In `-i` mode, loci removed for all samples and per-sample outliers stayed in every per-sample list. On the test data, one sample's list kept all 13 loci.

**Change.** In `-i` mode, `-gene` is added to each header unless it is already there:

```bash
sed -i "/-$GENE\$/! s/^\(>.*\)$/\1-$GENE/" $f
```

### 9. Single-core script did not run (`1_generate_consensus_sequences_single-core.sh`)

**Problem.** A `fi` closing `if [ "$BBMAP" = "TRUE" ]` was missing, which is a syntax error. Also, `echo -e \n` (unquoted) wrote a letter `n` at the end of every intronerated contig file.

**Change.** The `fi` was added, and `echo -e \n` became `echo ""`. Fixes 7 and 8 were applied too.

**Check.** The script now runs and gives the same files as the main script.

### 10. Shared BBSplit index (`3a_prepare_phasing_script.R`)

**Problem.** All phasing commands used BBSplit's default index folder, `./ref`, although each sample has its own references.

**Effect.** BBMap 38.96 and 39.01 notice that the references changed and rebuild the index. BBMap 40.07 does not, and stops at the second sample whose references differ.

**Change.** Each sample gets its own index folder, `<path_to_phasing_folder>/bbsplit_index/<sample>`, which is deleted after that sample's run (` path=... && rm -r ...`).

**Check.** Phasing ran with BBMap 38.96, 39.01 and 40.07, and each sample's index folder was deleted (the empty `bbsplit_index` folder stays). Upstream ran with 38.96 and 39.01 and stopped with 40.07.

## Not changed

- In `1_generate_consensus_sequences.sh`, `getopts` declares `b:`, so `-b` takes a value although the help describes it as a flag. `-b -s NAME` uses `-s` as the value of `-b`, and the sample is lost. Use `-b yes`. This was left unchanged so existing commands keep working.
- A few places match sample names as substrings (for example, single-end reads in `3a`), so names like `S1` and `S10` can be confused.
- `config.txt` defines `ID_read_pair1` and `ID_read_pair2` twice, in Part 2 and Part 3. The R scripts read the config as R code, so the Part 3 values are used in both parts.
- `2a_prepare_bbsplit_script.R` still uses BBSplit's default index folder, `./ref`, in the folder the script is run from. All samples there share the same references, so this works with BBMap 40.

## Tests

The tests used HybPiper's test dataset (13 loci). Synthetic 1:1 hybrids were made by mixing reads of two samples (1.1–13.6% divergent); each parent was also run alone at the same depth.

- **Read assignment:** a separate `samtools`-based recomputation of the converter's rule gave identical results on 3 samples. 97% of the read pairs HybPiper assigns to each locus are also assigned by the converter, which adds 0.6% of its own.
- **Full Captus workflow:** run from raw reads (clean, assemble, extract), the converter found Captus's cleaned reads by name, and assigned the same pairs as a run on raw reads to within 1%. `-m DNA` gave values close to `-m NUC`.
- **Captus versions:** the converter was developed with Captus from GitHub (commit `76e6c07`, which reports `v1.6.6b`), then checked with the v1.6.6 release. With salmon 1.10.3, the release gave the same best-hit sequence as GitHub Captus for 137 of 143 sample-locus pairs, and nearly the same reads per locus (mean Jaccard index 0.999). With salmon 2.14 the release could not estimate contig depth (see the [README](README.md#troubleshooting)).
- **Other converter checks:** single-end reads, Illumina names (`_R1_001`), reruns with and without `--overwrite`, an unknown sample, and sequence names of loci with more than 100 copies.
- **Agreement with HybPiper:** per-locus SNP proportions from Captus and HybPiper agree, r = 0.977 for CDS and 0.955 with introns (fixed scripts for both).
- **Phasing:** clade association recovered both parents of each hybrid. 92.4% of phased reads came from the correct parent. Phased CDS consensus sequences were within 0.01–0.11% of the true parent (0.54% for one).
- **Speed:** assigning reads takes about as long as `bwa mem` alone (48 s against 50 s on 360,000 read pairs).
- **End to end:** Parts 1–4 ran from the files in this repository, in normal and `-i` mode, on Captus and HybPiper input.
- **README walkthrough:** every command of the walkthrough was run as written, in a new environment made with the README's `conda create` command, from raw reads to the merged sequence lists. The hybrids had 100% locus heterozygosity and 2.9–6.4% allele divergence (non-hybrids 54–85% and 1.0–2.7%). Clade association assigned the phased hybrid's reads 43% and 44% to its two true parents, and 97.2% and 94.0% of its phased reads came from the correct parent. Exon mode, an optimized subset and the parallel conversion were also checked.

These tests are best cases: few loci, equal parental dosage, and the true parents as phasing references.
