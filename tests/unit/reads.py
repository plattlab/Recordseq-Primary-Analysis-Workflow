"""Synthetic Record-seq reads with the layout of the published data (see .test/simulate.py)."""
import random

PRIMER_END = "CCTAAAAGGAATTGAAAC"
REPEAT_START = "GTCGTACTTTACCTAAAAG"
DR1, DR2 = "GAATTGAAAC", "GTCGTACTTT"
FULL = "GTCGTACTTTACCTAAAAGGAATTGAAAC"
LBC = "ATTTGTACCAAGGTTCCTAG"
ADAPTER = "GATCGGAAGAGCACACGTCTGAACTCCAGTCACGATACAGTATCGATCTCGTATGCCGTCTTCTGCTTG"
A = "ACGTTGCAAGGCTTACCGATCGATGGCATTACGA"
B = "TTGACCGTAGCATCGGATACCGTTAGCAATGCCA"
C = "GGCATTCCAGTTAGCCTAGGACTTACGATGCAAT"


def single(spacer, umi="ACGTACGTAC", stagger="ACG", dr2=DR2):
    return (stagger + PRIMER_END + spacer + dr2 + REPEAT_START[10:] + LBC + umi + ADAPTER)[:151]


def double(new, old, stagger="ACG"):
    return (stagger + PRIMER_END + new + FULL + old + REPEAT_START + LBC + "ACGTACGTAC" + ADAPTER)[:151]


def junk(seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(151))


def fasta(reads):
    return "".join(f">r{i} {i} length=151\n{r}\n" for i, r in enumerate(reads, 1))
