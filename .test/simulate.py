#!/usr/bin/env python3
"""
Writes the simulated Record-seq data for the end-to-end test:
.test/data/*.fastq.gz and .test/expected/truth.json.

Run from anywhere:  python .test/simulate.py
The output is deterministic (fixed seed); re-running gives the same reads.

Read layout, as in the published example data (SRR18364655, 151 nt):

  [stagger 0-8] CCTAAAAGGAATTGAAAC [new spacer] GTCGTACTTTACCTAAAAG
  ATTTGTACCAAGGTTCCTAG (LBC) [UMI, 10 nt] [adapter ...]

A read with two new spacers has the full repeat between them and, at 151 nt,
ends before the LBC and UMI, as in real data.

Samples:
  S1, S10  each split over two lanes (S1_L001, S1_L002, S10_L001, S10_L002),
           so lane merging must keep S1 and S10 apart
  S3       one FASTQ file
  NC       negative control: reads without repeats, so no LBC and no spacers

Each spacer sample contains, besides random genome and plasmid spacers:
  - a genome and a plasmid spacer with the same start and length
  - the same genome interval read from both strands
  - a spacer and a one-mismatch variant of it at the same position
  - reads with one mismatch in DR1 or DR2 (these go through the WFA aligner)
  - reads with two new spacers (rank 1 and rank 2)
  - PCR duplicates (several reads with the same UMI and spacer)
  - junk reads without LBC

truth.json lists, per sample, every spacer with its reference position and
how many reads carry it at rank 1 and rank 2, plus read-level totals. The
test derives the expected count tables from it and the reference GFFs.
"""
import gzip
import json
import os
import random
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "references")
DATA = os.path.join(HERE, "data")
EXPECTED = os.path.join(HERE, "expected")

PRIMER_END = "CCTAAAAGGAATTGAAAC"  # end of the repeat 5' of the new spacer (ends with DR1)
REPEAT_START = "GTCGTACTTTACCTAAAAG"  # start of the repeat 3' of the spacer (starts with DR2)
FULL = "GTCGTACTTTACCTAAAAGGAATTGAAAC"
DR1, DR2 = "GAATTGAAAC", "GTCGTACTTT"
LBC = "ATTTGTACCAAGGTTCCTAG"
ADAPTER = "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGATACAGTATCGATCTCGTATGCCGTCTTCTGCTTG"
READ_LEN = 151
K = 20  # bowtie2 seed length in the pipeline (-L 20); spacers must have unique 20-mers

SEED = 20261127
rng = random.Random(SEED)


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_fasta(path):
    with open(path) as f:
        name = f.readline()[1:].split()[0]
        return name, "".join(line.strip() for line in f).upper()


def read_genes(path):
    """(start, end, name) of 'gene' features, 1-based inclusive."""
    genes = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            attrs = dict(a.split("=", 1) for a in c[8].split(";") if "=" in a)
            genes.append((int(c[3]), int(c[4]), attrs.get("gene", "")))
    return genes


GENOME, GENOME_SEQ = read_fasta(os.path.join(REF, "U00096.3", "U00096.3.fasta"))
PLASMID, PLASMID_SEQ = read_fasta(os.path.join(REF, "pFS_0453", "pFS_0453.fasta"))
GENES = {
    GENOME: read_genes(os.path.join(REF, "U00096.3", "U00096.3.gff3")),
    PLASMID: read_genes(os.path.join(REF, "pFS_0453", "pFS_0453.gff3")),
}
SEQS = {GENOME: GENOME_SEQ, PLASMID: PLASMID_SEQ}

KMERS = Counter()
for s in SEQS.values():
    for strand_seq in (s, revcomp(s)):
        for i in range(len(strand_seq) - K + 1):
            KMERS[strand_seq[i : i + K]] += 1

FORBIDDEN = [DR1, DR2, LBC[:10], LBC[10:], "CCTAAAAG", "ACCTAAAA"]
used_starts = {GENOME: set(), PLASMID: set()}


def within_one_mismatch(a, b):
    return len(a) == len(b) and sum(x != y for x, y in zip(a, b)) <= 1


def near_motif(seq):
    """True if seq contains DR1/DR2 with at most one mismatch, or other read elements."""
    if any(m in seq for m in FORBIDDEN):
        return True
    for motif in (DR1, DR2):
        for i in range(len(seq) - len(motif) + 1):
            if within_one_mismatch(seq[i : i + len(motif)], motif):
                return True
    return False


def gene_of(contig, start, length):
    """Name of the single gene that contains [start, start+length) and is the
    only gene overlapping it; None otherwise (start is 1-based)."""
    end = start + length - 1
    overlapping = [g for g in GENES[contig] if g[0] <= end and g[1] >= start]
    if len(overlapping) == 1 and overlapping[0][0] <= start and overlapping[0][1] >= end:
        return overlapping[0][2]
    return None


def acceptable(contig, start, length, in_gene=True):
    """start is 1-based."""
    s = SEQS[contig][start - 1 : start - 1 + length]
    if len(s) != length or "N" in s:
        return False
    if any(KMERS[s[i : i + K]] != 1 for i in range(length - K + 1)):
        return False
    if near_motif(s) or near_motif(revcomp(s)):
        return False
    if in_gene and gene_of(contig, start, length) is None:
        return False
    return all(abs(start - u) > 40 for u in used_starts[contig])


def pick(contig, length, lo=100, hi=None, in_gene=True):
    hi = hi or len(SEQS[contig]) - length - 100
    for _ in range(100000):
        start = rng.randint(lo, hi)
        if acceptable(contig, start, length, in_gene):
            used_starts[contig].add(start)
            return start
    raise RuntimeError(f"no position found on {contig}")


def spacer(contig, start, length, strand):
    s = SEQS[contig][start - 1 : start - 1 + length]
    return s if strand == "+" else revcomp(s)


def random_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def build_read(parts):
    read = "".join(parts) + ADAPTER
    while len(read) < READ_LEN:
        read += random_seq(READ_LEN - len(read))
    return read[:READ_LEN]


def mutate(motif, pos):
    alt = rng.choice([b for b in "ACGT" if b != motif[pos]])
    return motif[:pos] + alt + motif[pos + 1 :]


def alternative_motif_hits(read, motif, intended):
    """Places other than `intended` where motif aligns with <= 1 edit."""
    hits = []
    for width in (len(motif) - 1, len(motif), len(motif) + 1):
        for i in range(len(read) - width + 1):
            if abs(i - intended) <= 2:
                continue
            if edit_distance_leq1(read[i : i + width], motif):
                hits.append(i)
    return hits


def edit_distance_leq1(a, b):
    if len(a) == len(b):
        return within_one_mismatch(a, b)
    if abs(len(a) - len(b)) != 1:
        return False
    if len(a) > len(b):
        a, b = b, a
    for i in range(len(b)):
        if a == b[:i] + b[i + 1 :]:
            return True
    return False


def single_read(sp, umi, mutation):
    """Read with one new spacer. mutation: None, 'DR1' or 'DR2'."""
    while True:
        stagger = random_seq(rng.randint(0, 8))
        primer, repeat = PRIMER_END, REPEAT_START
        if mutation == "DR1":
            primer = PRIMER_END[:8] + mutate(DR1, 4)
        elif mutation == "DR2":
            repeat = mutate(DR2, 4) + REPEAT_START[10:]
        read = build_read([stagger, primer, sp, repeat, LBC, umi])
        if mutation is None:
            return read
        motif = DR1 if mutation == "DR1" else DR2
        intended = len(stagger) + (8 if mutation == "DR1" else len(PRIMER_END) + len(sp))
        if not alternative_motif_hits(read, motif, intended):
            return read


def double_read(new, old):
    return build_read([random_seq(rng.randint(0, 8)), PRIMER_END, new, FULL, old, REPEAT_START, LBC, random_seq(10)])


def junk_read():
    while True:
        r = random_seq(READ_LEN)
        if LBC[:10] not in r and LBC[10:] not in r and DR1 not in r and DR2 not in r:
            return r


def simulate_sample(name):
    spacers = {}  # seq -> record
    singles = []  # (seq, umi, mutation)
    reads = []

    def add(contig, start, length, strand, kind, seq=None):
        seq = seq or spacer(contig, start, length, strand)
        spacers[seq] = {
            "seq": seq, "contig": contig, "strand": strand, "pos": start,
            "length": length, "kind": kind, "rank1_reads": 0, "rank2_reads": 0,
            "molecules": 0,
        }
        return seq

    L = lambda: rng.choice([32, 33, 33, 34])

    # random genome and plasmid spacers
    for _ in range(18):
        ln = L()
        add(GENOME, pick(GENOME, ln), ln, rng.choice("+-"), "genome")
    for _ in range(6):
        ln = L()
        add(PLASMID, pick(PLASMID, ln, in_gene=True), ln, rng.choice("+-"), "plasmid")

    # same start and length on genome and plasmid (genome start <= plasmid length)
    ln = 33
    for _ in range(100000):
        start = rng.randint(150, len(PLASMID_SEQ) - ln - 150)
        if acceptable(GENOME, start, ln) and acceptable(PLASMID, start, ln, in_gene=False):
            used_starts[GENOME].add(start)
            used_starts[PLASMID].add(start)
            break
    else:
        raise RuntimeError("no shared genome/plasmid start found")
    add(GENOME, start, ln, "+", "collision_genome")
    add(PLASMID, start, ln, "+", "collision_plasmid")

    # the same genome interval on both strands
    ln = L()
    start = pick(GENOME, ln)
    add(GENOME, start, ln, "+", "both_strands")
    add(GENOME, start, ln, "-", "both_strands")

    # a spacer and a one-mismatch variant at the same position
    ln = L()
    start = pick(GENOME, ln)
    exact = add(GENOME, start, ln, "+", "variant_pair")
    mid = ln // 2
    while True:
        variant = exact[:mid] + rng.choice([b for b in "ACGT" if b != exact[mid]]) + exact[mid + 1 :]
        if not near_motif(variant):
            break
    add(GENOME, start, ln, "+", "variant_pair", seq=variant)

    # single-spacer reads: 1-3 molecules (UMIs) per spacer, 1-3 reads (PCR duplicates) each
    umis = set()
    for seq, rec in spacers.items():
        for _ in range(rng.randint(1, 3)):
            while True:
                umi = random_seq(10)
                if umi not in umis and not near_motif(umi):
                    umis.add(umi)
                    break
            rec["molecules"] += 1
            for _ in range(rng.randint(1, 3)):
                mutation = rng.choices([None, "DR1", "DR2"], weights=[8, 1, 1])[0]
                singles.append((seq, umi, mutation))
                rec["rank1_reads"] += 1

    for seq, umi, mutation in singles:
        reads.append(single_read(seq, umi, mutation))

    # reads with two new spacers; both are fresh genome spacers
    doubles = 0
    for _ in range(3):
        ln1, ln2 = L(), L()
        new = add(GENOME, pick(GENOME, ln1), ln1, rng.choice("+-"), "double_new")
        old = add(GENOME, pick(GENOME, ln2), ln2, rng.choice("+-"), "double_old")
        for _ in range(rng.randint(1, 2)):
            reads.append(double_read(new, old))
            spacers[new]["rank1_reads"] += 1
            spacers[old]["rank2_reads"] += 1
            doubles += 1

    junk = 8
    reads += [junk_read() for _ in range(junk)]
    rng.shuffle(reads)

    return reads, {
        "spacers": sorted(spacers.values(), key=lambda r: (r["contig"], r["pos"], r["strand"], r["seq"])),
        "reads": len(reads),
        "junk_reads": junk,
        "double_reads": doubles,
        "mutated_dr_reads": sum(1 for s in singles if s[2]),
    }


def negative_control():
    reads = []
    for _ in range(20):  # leader-side repeat end followed by LBC, no spacer and no DR2
        reads.append(build_read([random_seq(rng.randint(0, 8)), PRIMER_END, LBC, random_seq(10)]))
    reads += [junk_read() for _ in range(10)]
    return reads


# NextSeq-style binned qualities (Q36 'E', Q32 'A', Q27 '<'), high enough that
# trimmomatic (SLIDINGWINDOW:4:15) trims nothing. A string of only 'I' would
# not do: it is valid Phred+33 and Phred+64 alike, and trimmomatic stops with
# "Unable to detect quality encoding".
QUALITY = ("EEEEEEAEEEEE<" * 12)[:READ_LEN]


def write_fastq(path, sample, reads, first_index=1):
    # mtime=0 keeps the gzip bytes identical between runs
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
        for i, r in enumerate(reads, start=first_index):
            gz.write(f"@{sample}.{i} {i} length={len(r)}\n{r}\n+\n{QUALITY[:len(r)]}\n".encode())


def main():
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(EXPECTED, exist_ok=True)
    for f in os.listdir(DATA):
        if f.endswith(".fastq.gz"):
            os.remove(os.path.join(DATA, f))

    truth = {"seed": SEED, "read_length": READ_LEN, "lbc": LBC, "samples": {}, "files": {}}
    for sample in ("S1", "S10", "S3"):
        reads, info = simulate_sample(sample)
        truth["samples"][sample] = info
        if sample in ("S1", "S10"):  # split over two lanes
            cut = len(reads) // 2
            write_fastq(os.path.join(DATA, f"{sample}_L001.fastq.gz"), sample, reads[:cut])
            write_fastq(os.path.join(DATA, f"{sample}_L002.fastq.gz"), sample, reads[cut:], cut + 1)
            truth["files"][sample] = [f"{sample}_L001.fastq.gz", f"{sample}_L002.fastq.gz"]
        else:
            write_fastq(os.path.join(DATA, f"{sample}.fastq.gz"), sample, reads)
            truth["files"][sample] = [f"{sample}.fastq.gz"]

    nc = negative_control()
    write_fastq(os.path.join(DATA, "NC.fastq.gz"), "NC", nc)
    truth["samples"]["NC"] = {"spacers": [], "reads": len(nc), "junk_reads": 10, "double_reads": 0,
                              "mutated_dr_reads": 0, "negative_control": True}
    truth["files"]["NC"] = ["NC.fastq.gz"]

    with open(os.path.join(EXPECTED, "truth.json"), "w") as f:
        json.dump(truth, f, indent=1, sort_keys=True)
        f.write("\n")
    for s, info in truth["samples"].items():
        print(f"{s}: {info['reads']} reads, {len(info['spacers'])} spacers")


if __name__ == "__main__":
    main()
