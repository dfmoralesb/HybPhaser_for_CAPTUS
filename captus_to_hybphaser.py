#!/usr/bin/env python3
"""
captus_to_hybphaser.py

Lets HybPhaser use Captus output. HybPhaser reads HybPiper's folders, so this script writes the same
files from the output of `captus_assembly extract` and the reads Captus used:

  OUT/SAMPLE/genes_with_seqs.txt
  OUT/SAMPLE/LOCUS/LOCUS_interleaved.fasta     read pairs assigned to the locus (paired-end reads)
  OUT/SAMPLE/LOCUS/LOCUS_unpaired.fasta        reads assigned to the locus (single-end reads)
  OUT/SAMPLE/LOCUS/SAMPLE/sequences/FNA/LOCUS.FNA                   Captus best hit, coding sequence
  OUT/SAMPLE/LOCUS/SAMPLE/sequences/intron/LOCUS_supercontig.fasta  Captus best hit, gene with introns

OUT is then given to HybPhaser's 1_generate_consensus_sequences.sh as -p (the "HybPiper folder").

How reads are assigned to loci
  HybPiper sorts reads into loci before assembling, so HybPhaser can take each locus's reads from
  its folders. Captus assembles all reads together and keeps no such sorting. Here, all reads of a
  sample are mapped with BWA-MEM to every copy Captus extracted for every locus (hits 00, 01, ...),
  and a read pair goes to a locus when either read maps to any of its copies. HybPhaser then maps
  those reads back to the best hit (00), as it does with HybPiper's main sequence.

  Mapping to all copies matters: when the two parental alleles of a hybrid were assembled into
  separate copies, each read maps best to its own copy, and keeping only reads that map best to hit
  00 hides most of the heterozygosity that HybPhaser measures.

Sequences used
  -m NUC (default): FNA = NUC_coding_NT.fna;  supercontig = NUC_genes_flanked.fna
                    (or NUC_genes.fna with --intron_seq unflanked)
  -m DNA:           FNA = DNA_matches.fna;    supercontig = DNA_matches_flanked.fna
                    (or DNA_matches.fna with --intron_seq unflanked)
  Reads are recruited with the flanked file of all copies (the unflanked one if it is missing).
  HybPiper builds its supercontigs from whole SPAdes contigs (flanks included, joined with 10 Ns),
  so they correspond to Captus's flanked genes rather than to its genes without flanks.

Requires Python 3.6+ and bwa in the PATH (bwa is already a HybPhaser dependency).
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

VERSION = "0.1"
SEP = "__"  # Captus separator in sequence names: SAMPLE__LOCUS__HIT
EXT_SUFFIX = "__captus-ext"
FASTQ_EXTS = (".fq", ".fastq", ".fq.gz", ".fastq.gz")
MARKERS = {
    "NUC": {"dir": "01_coding_NUC", "fna": "NUC_coding_NT.fna",
            "flanked": "NUC_genes_flanked.fna", "unflanked": "NUC_genes.fna"},
    "DNA": {"dir": "04_misc_DNA", "fna": "DNA_matches.fna",
            "flanked": "DNA_matches_flanked.fna", "unflanked": "DNA_matches.fna"},
}
COMPLEMENT = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")
BUFFER_LIMIT = 200_000_000  # characters of reads kept in memory before writing to disk


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def read_fasta(path):
    """Yield (first word of header, sequence)."""
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def split_captus_name(name):
    """SAMPLE__LOCUS__HIT -> (LOCUS, HIT). Loci with a single copy have no __HIT part."""
    parts = name.split(SEP)
    if len(parts) >= 3 and parts[-1].isdigit():  # Captus writes f"{hit:02}": 00, 01, ... 99, 100
        return SEP.join(parts[1:-1]), parts[-1]
    return SEP.join(parts[1:]), "00"


def find_reads(reads_dir):
    """Pair FASTQ files as Captus does: SAMPLE_R1[._]... and SAMPLE_R2[._]...; R1 alone = single-end."""
    files = sorted(p for p in Path(reads_dir).iterdir()
                   if p.name.endswith(FASTQ_EXTS) and not p.name.startswith("."))
    names = {p.name for p in files}
    found = {}
    for p in files:
        for tag in ("_R1.", "_R1_"):
            if tag in p.name:
                sample = "_R1".join(p.name.split("_R1")[:-1])
                r2 = p.name.replace(tag, tag.replace("1", "2"))
                found.setdefault(sample, (p, Path(reads_dir, r2) if r2 in names else None))
                break
    return found


class Bins:
    """Collect read text per locus and write it in large blocks (few open files, bounded memory)."""

    def __init__(self, path_of):
        self.path_of = path_of
        self.buf = defaultdict(list)
        self.size = 0
        self.started = set()

    def add(self, locus, text):
        self.buf[locus].append(text)
        self.size += len(text)
        if self.size > BUFFER_LIMIT:
            self.flush()

    def flush(self):
        for locus, chunks in self.buf.items():
            with open(self.path_of(locus), "a" if locus in self.started else "w") as fh:
                fh.write("".join(chunks))
            self.started.add(locus)
        self.buf.clear()
        self.size = 0


def convert_sample(sample, ext_dir, r1, r2, out_dir, marker, intron_seq, threads, target_loci):
    t0 = time.time()
    m = MARKERS[marker]
    mdir = Path(ext_dir, f"{sample}{EXT_SUFFIX}", m["dir"])
    fna_file = Path(mdir, m["fna"])
    intron_file = Path(mdir, m[intron_seq])
    recruit_file = Path(mdir, m["flanked"])
    if not recruit_file.is_file():
        recruit_file = Path(mdir, m["unflanked"])
    for f in (fna_file, intron_file, recruit_file):
        if not f.is_file():
            log(f"  {sample}: SKIPPED, {f} not found")
            return None

    # best hit (00) of each locus: coding sequence and gene sequence
    best_fna, best_intron, copies = {}, {}, Counter()
    for name, seq in read_fasta(fna_file):
        locus, hit = split_captus_name(name)
        copies[locus] += 1
        if hit == "00":
            best_fna[locus] = seq
    for name, seq in read_fasta(intron_file):
        locus, hit = split_captus_name(name)
        if hit == "00":
            best_intron[locus] = seq
    loci = sorted(best_fna)
    if not loci:
        log(f"  {sample}: SKIPPED, no loci in {fna_file}")
        return None
    if target_loci is not None:
        unknown = [l for l in loci if l not in target_loci]
        if unknown:
            log(f"  {sample}: WARNING, {len(unknown)} Captus loci are not in the target file and"
                f" HybPhaser will ignore them (e.g. {', '.join(unknown[:3])})")

    sample_out = Path(out_dir, sample)
    if sample_out.exists():
        shutil.rmtree(sample_out)
    for locus in loci:
        seqdir = Path(sample_out, locus, sample, "sequences")
        Path(seqdir, "FNA").mkdir(parents=True)
        Path(seqdir, "intron").mkdir()
        Path(seqdir, "FNA", f"{locus}.FNA").write_text(f">{sample}\n{best_fna[locus]}\n")
        if locus in best_intron:
            Path(seqdir, "intron", f"{locus}_supercontig.fasta").write_text(
                f">{sample}\n{best_intron[locus]}\n")

    # map all reads to all copies of all loci
    tmp = Path(tempfile.mkdtemp(prefix=".recruit_", dir=sample_out))
    ref = Path(tmp, "recruit.fasta")
    ref2locus = {}
    with open(ref, "w") as fh:
        for name, seq in read_fasta(recruit_file):
            locus, _ = split_captus_name(name)
            if locus in best_fna:
                ref2locus[name] = locus
                fh.write(f">{name}\n{seq}\n")
    subprocess.run(["bwa", "index", str(ref)], stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, check=True)
    bwa_log = Path(tmp, "bwa.log")
    cmd = ["bwa", "mem", "-v", "1", "-t", str(threads), str(ref), str(r1)] + ([str(r2)] if r2 else [])
    paired = r2 is not None
    inter = Bins(lambda l: Path(sample_out, l, f"{l}_interleaved.fasta"))
    unpaired = Bins(lambda l: Path(sample_out, l, f"{l}_unpaired.fasta"))
    n_reads = n_assigned = 0
    per_locus = Counter()

    def assign(group):
        nonlocal n_reads, n_assigned
        targets, seqs = set(), {}
        for f in group:
            flag = int(f[1])
            if not flag & 4:
                targets.add(ref2locus[f[2]])
            if flag & 0x900:  # secondary or supplementary: locus only, sequence comes from primary
                continue
            seq = f[9]
            if flag & 16:
                seq = seq.translate(COMPLEMENT)[::-1]
            seqs[1 if flag & 64 else 2 if flag & 128 else 0] = seq
        n_reads += 1
        if not targets:
            return
        n_assigned += 1
        qname = group[0][0]
        if paired and 1 in seqs and 2 in seqs:
            text, bins = f">{qname}\n{seqs[1]}\n>{qname}\n{seqs[2]}\n", inter
        else:
            text = "".join(f">{qname}\n{s}\n" for s in seqs.values())
            bins = unpaired
        for locus in targets:
            bins.add(locus, text)
            per_locus[locus] += 1

    with open(bwa_log, "w") as err:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err,
                                universal_newlines=True, bufsize=1 << 20)
        group, current = [], None
        for line in proc.stdout:
            if line[0] == "@":
                continue
            f = line.split("\t", 10)
            if f[0] != current:
                if group:
                    assign(group)
                group, current = [], f[0]
            group.append(f)
        if group:
            assign(group)
        proc.wait()
    if proc.returncode != 0:
        log(f"  {sample}: ERROR, bwa mem failed:\n{bwa_log.read_text()}")
        return None
    inter.flush()
    unpaired.flush()
    shutil.rmtree(tmp)

    # every locus gets a reads file, even if no read was assigned to it, so HybPhaser finds one
    for locus in loci:
        name = "interleaved" if paired else "unpaired"
        f = Path(sample_out, locus, f"{locus}_{name}.fasta")
        if not f.exists():
            f.touch()
    Path(sample_out, "genes_with_seqs.txt").write_text(
        "".join(f"{l}\t{len(best_fna[l])}\n" for l in loci))
    unit = "pairs" if paired else "reads"
    with open(Path(sample_out, "captus_to_hybphaser_stats.tsv"), "w") as fh:
        fh.write(f"locus\tcaptus_copies\tFNA_length\tsupercontig_length\t{unit}_assigned\n")
        for l in loci:
            fh.write(f"{l}\t{copies[l]}\t{len(best_fna[l])}\t{len(best_intron.get(l, ''))}"
                     f"\t{per_locus[l]}\n")
    log(f"  {sample}: {len(loci)} loci ({sum(copies[l] > 1 for l in loci)} with >1 copy), "
        f"{n_assigned:,} of {n_reads:,} {'read pairs' if paired else 'reads'} assigned to loci "
        f"({100 * n_assigned / max(n_reads, 1):.1f}%), {time.time() - t0:.0f} s")
    return sample


def main():
    ap = argparse.ArgumentParser(
        description="Write Captus output in the HybPiper layout that HybPhaser reads.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Example:\n"
               "  python captus_to_hybphaser.py -e 03_extractions -r 01_clean_reads -o captus4hybphaser -t 4\n"
               "  bash 1_generate_consensus_sequences.sh -p captus4hybphaser -n captus4hybphaser/namelist.txt -o HybPhaser_out\n")
    ap.add_argument("-e", "--extractions", required=True,
                    help="Captus extract output folder (holds SAMPLE__captus-ext folders)")
    ap.add_argument("-r", "--reads", required=True,
                    help="folder with the reads Captus assembled, usually 01_clean_reads "
                         "(SAMPLE_R1/_R2 files as Captus names them)")
    ap.add_argument("-o", "--out", required=True, help="output folder (HybPiper-like layout)")
    who = ap.add_mutually_exclusive_group()
    who.add_argument("-n", "--namelist", help="file with sample names, one per line (default: all samples)")
    who.add_argument("-s", "--sample", nargs="+",
                     help="sample name(s) to convert, e.g. to run samples in parallel")
    ap.add_argument("-m", "--marker", choices=sorted(MARKERS), default="NUC",
                    help="Captus marker type (default: NUC)")
    ap.add_argument("--intron_seq", choices=["flanked", "unflanked"], default="flanked",
                    help="sequence given to HybPhaser -i as the supercontig: genes with flanks "
                         "(default, closest to HybPiper) or without")
    ap.add_argument("--targets", help="target file given to HybPhaser; if set, warn about Captus "
                                      "loci whose names HybPhaser will not find in it")
    ap.add_argument("-t", "--threads", type=int, default=4, help="threads for bwa mem (default: 4)")
    ap.add_argument("--overwrite", action="store_true",
                    help="convert samples again even if their output exists")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    if shutil.which("bwa") is None:
        sys.exit("ERROR: bwa not found in PATH")
    ext_dir = Path(a.extractions)
    available = sorted(p.name[: -len(EXT_SUFFIX)] for p in ext_dir.glob(f"*{EXT_SUFFIX}") if p.is_dir())
    if a.sample:
        samples = a.sample
    elif a.namelist:
        samples = [l.strip() for l in open(a.namelist) if l.strip()]
    else:
        samples = available
    missing = [s for s in samples if s not in available]
    if missing:
        log(f"WARNING: no Captus extraction for {len(missing)} sample(s): {', '.join(missing[:10])}")
    reads = find_reads(a.reads)
    target_loci = None
    if a.targets:
        # HybPhaser takes the locus name after the last "-" of each target name
        target_loci = {name.split("-")[-1] for name, _ in read_fasta(a.targets)}

    Path(a.out).mkdir(parents=True, exist_ok=True)
    log(f"captus_to_hybphaser {VERSION}: {len(samples)} sample(s), marker {a.marker}, "
        f"supercontig = {a.intron_seq} genes")
    done = []
    for s in samples:
        if s in missing:
            continue
        if s not in reads:
            log(f"  {s}: SKIPPED, no {s}_R1 reads in {a.reads}")
            continue
        if Path(a.out, s, "genes_with_seqs.txt").is_file() and not a.overwrite:
            log(f"  {s}: already converted (use --overwrite to redo)")
            done.append(s)
            continue
        r1, r2 = reads[s]
        if convert_sample(s, ext_dir, r1, r2, a.out, a.marker, a.intron_seq, a.threads, target_loci):
            done.append(s)
    if not a.sample:
        Path(a.out, "namelist.txt").write_text("".join(f"{s}\n" for s in done))
        log(f"{len(done)} sample(s) ready; namelist for HybPhaser: {Path(a.out, 'namelist.txt')}")
    if len(done) < len(samples):
        sys.exit(1)


if __name__ == "__main__":
    main()
