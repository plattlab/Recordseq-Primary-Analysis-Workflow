# Tanmay Tanna, Florian Hugi
# 2026
# Merges individual spacer count files into a global summary table.
# Handles read and UMI counts, supporting streaming for large datasets.
# Used in rule: spacer_counts_merge

import argparse
import gzip
import os
import sys
from collections import defaultdict


def open_maybe_gzip(path, mode="rt"):
    """
    Opens a file, handling .gz extension automatically.
    """
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def is_intlike(x: str) -> bool:
    """
    Checks if a string can be converted to an integer.
    """
    try:
        int(x)
        return True
    except:
        return False


def parse_args():
    p = argparse.ArgumentParser(
        description="Merge spacer_counts TSVs into a global summary (fast, streaming)."
    )
    p.add_argument(
        "--in",
        dest="inputs",
        nargs="+",
        required=True,
        help="Input spacer_counts TSVs (.tsv or .tsv.gz)",
    )
    p.add_argument(
        "--out-global",
        required=True,
        help="Output merged TSV (.tsv or .tsv.gz): columns: spacer\ttotal_reads\ttotal_umis",
    )
    return p.parse_args()


def main():
    args = parse_args()
    total_reads = defaultdict(int)
    total_umis = defaultdict(int)
    any_numeric_umis = False
    any_non_numeric_umis = False

    for path in args.inputs:
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            continue
        with open_maybe_gzip(path, "rt") as fh:
            first = True
            for line in fh:
                if not line.strip():
                    continue
                if first:
                    first = False

                    if line.lower().startswith("spacer\tsample\tn_reads\tn_umis"):
                        continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                spacer, _sample, n_reads_s, n_umis_s = (
                    parts[0],
                    parts[1],
                    parts[2],
                    parts[3],
                )

                if is_intlike(n_reads_s):
                    total_reads[spacer] += int(n_reads_s)

                if n_umis_s.upper() == "NA":
                    any_non_numeric_umis = True
                elif is_intlike(n_umis_s):
                    any_numeric_umis = True
                    total_umis[spacer] += int(n_umis_s)
                else:
                    any_non_numeric_umis = True

    write_numeric_umis = any_numeric_umis and not any_non_numeric_umis

    with open_maybe_gzip(args.out_global, "wt") as out:
        out.write("spacer\ttotal_reads\ttotal_umis\n")
        for spacer, r in total_reads.items():
            if write_numeric_umis:
                out.write(f"{spacer}\t{r}\t{total_umis.get(spacer, 0)}\n")
            else:
                out.write(f"{spacer}\t{r}\tNA\n")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        sys.stderr.write(f"[ERROR] {e}\n")
        sys.exit(1)
