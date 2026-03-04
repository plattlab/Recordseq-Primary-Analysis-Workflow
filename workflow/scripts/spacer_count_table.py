# Florian Hugi
# 2026
# Counts unique spacer sequences from extracted FASTA files.
# Generates a TSV table with read and UMI counts.
# Used in rule: spacer_counts (or spacer_count_table)

import argparse
import gzip
import os
import re
import sys
from collections import defaultdict


def open_maybe_gzip(path, mode="rt"):
    """
    Opens a file, handling .gz extension automatically.
    """
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def fasta_iter(path):
    """
    Yields (header, seq) tuples from a FASTA file (plain or gz).
    """
    with open_maybe_gzip(path, "rt") as fh:
        header = None
        seq_chunks = []
        for line in fh:
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield (header, "".join(seq_chunks).strip())
                header = line.strip()[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
        if header is not None:
            yield (header, "".join(seq_chunks).strip())


_re_seqpos_general_all = re.compile(r"_sequence_(\d+)($|[^0-9])")
_re_pos_general_umi = re.compile(r"_spacerPosition_(\d+)($|[^0-9])")


def keep_nonumi_entry_legacy(header: str) -> bool:
    """
    Legacy .all.fasta: drop distal entries from multi-acq reads.
    """
    if "_doubleAcquisitions_" in header and "distal" in header:
        return False

    return True


def keep_nonumi_entry_general(header: str) -> bool:
    """
    General .all.fasta: keep only first (proximal) from multi-acq reads.
    """
    m = _re_seqpos_general_all.search(header)
    if not m:
        return True
    pos = int(m.group(1))
    return pos == 1


def keep_umi_entry_legacy(header: str) -> bool:
    """
    Legacy .umi.fasta: same rule; also accept optional _spacerPosition_0 for split writes.
    """
    if (
        "_doubleAcquisitions_both_distal" in header
        or "_doubleAcquisitions_distal" in header
    ):
        return False
    m = _re_pos_general_umi.search(header)
    if m:
        return int(m.group(1)) == 0
    return True


def keep_umi_entry_general(header: str) -> bool:
    """
    General .umi.fasta: keep only _spacerPosition_0 (proximal) or unsuffixed (single).
    """
    m = _re_pos_general_umi.search(header)
    if not m:
        return True
    return int(m.group(1)) == 0


def detect_extractor_mode_from_all_header(header: str):
    """
    Heuristic: infer 'legacy' vs 'general' from a single .all.fasta header.
    """
    if "_doubleAcquisitions_" in header:
        return "legacy"
    if "_sequence_" in header:
        return "general"
    if "_sequence_" in header:
        return "general"
    return "general"


def parse_args():
    p = argparse.ArgumentParser(
        description="Count spacers per sequence without overcounting multi-acquisition reads."
    )
    p.add_argument(
        "--all-fasta", required=True, help="Path to {sample}.all.fasta (plain or .gz)"
    )
    p.add_argument(
        "--umi-fasta",
        default="",
        help="Optional path to {sample}.umi.fasta (plain or .gz)",
    )
    p.add_argument(
        "--sample",
        default="",
        help="Sample name (optional; otherwise derived from file name)",
    )
    p.add_argument("--out-tsv", required=True, help="Output TSV (optionally .gz)")
    return p.parse_args()


def maybe_parse_umi_from_header(header: str):
    """
    Extracts UMI from the header if explicitly present (e.g., UMI=...).
    """
    m = re.search(r"UMI=([ACGTNacgtn]+)", header)
    return m.group(1).upper() if m else None


def main():
    args = parse_args()
    sample = args.sample or os.path.basename(args.all_fasta).split(".all.fasta")[0]

    sample = args.sample or os.path.basename(args.all_fasta).split(".all.fasta")[0]

    mode = "general"
    first_header = None
    for h, _ in fasta_iter(args.all_fasta):
        first_header = h
        break
    if first_header is None:
        with open_maybe_gzip(args.out_tsv, "wt") as outfh:
            outfh.write("spacer\tsample\tn_reads\tn_umis\n")
        return
    mode = detect_extractor_mode_from_all_header(first_header)

    mode = detect_extractor_mode_from_all_header(first_header)

    keep_all = (
        keep_nonumi_entry_general if mode == "general" else keep_nonumi_entry_legacy
    )
    keep_umi = keep_umi_entry_general if mode == "general" else keep_umi_entry_legacy

    read_counts = defaultdict(int)
    for header, seq in fasta_iter(args.all_fasta):
        if not seq:
            continue
        if keep_all(header):
            read_counts[seq] += 1

        if keep_all(header):
            read_counts[seq] += 1

    umi_counts = defaultdict(int)
    has_umi_data = False

    if (
        args.umi_fasta
        and os.path.exists(args.umi_fasta)
        and os.path.getsize(args.umi_fasta) > 0
    ):
        has_umi_data = True
        for header, seq in fasta_iter(args.umi_fasta):
            if not seq:
                continue
        for header, seq in fasta_iter(args.umi_fasta):
            if not seq:
                continue
            if keep_umi(header):
                umi_counts[seq] += 1

    with open_maybe_gzip(args.out_tsv, "wt") as outfh:
        outfh.write("spacer\tsample\tn_reads\tn_umis\n")
        for seq, n in read_counts.items():
            if has_umi_data:
                n_umis = umi_counts.get(seq, 0)
            else:
                n_umis = "NA"
            outfh.write(f"{seq}\t{sample}\t{n}\t{n_umis}\n")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        sys.stderr.write(f"[ERROR] {e}\n")
        sys.exit(1)
