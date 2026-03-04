# Tanmay Tanna, Florian Hugi
# 2026
# Checks for the existence of Bowtie2 indices for genome and plasmids.
# Reports status to a TSV file.
# Used in rule: prepare_bowtie_indices
import argparse
import os
import sys
from glob import glob

REQUIRED_MIN_INDEX_FILES = 6
RULE_NAME = "prepare_bowtie_indices"


def has_bowtie2_index(ref_dir: str) -> bool:
    """
    Checks if the specified directory contains a valid Bowtie2 index (at least 6 files).
    """
    if not os.path.isdir(ref_dir):
        return False
    bt2 = glob(os.path.join(ref_dir, "*.bt2"))
    bt2l = glob(os.path.join(ref_dir, "*.bt2l"))
    return (len(bt2) + len(bt2l)) >= REQUIRED_MIN_INDEX_FILES


def ensure_parent(path: str):
    """
    Ensures that the parent directory of the given path exists.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)


def append_row_status(rule, sample, status, severity, reason, status_tsv):
    """
    Appends a status row to the TSV file.
    """
    ensure_parent(status_tsv)
    with open(status_tsv, "a", encoding="utf-8") as f:
        f.write("\t".join([rule, sample, status, severity, reason]) + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--genomePath", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--plasmids", default="")
    p.add_argument("--status-tsv", required=True)
    args = p.parse_args()

    refs = []
    refs.append(("genome", os.path.join(args.genomePath, args.genome)))
    plasmids = [x.strip() for x in args.plasmids.split(",") if x.strip()]
    for pl in plasmids:
        refs.append((f"plasmid:{pl}", os.path.join(args.genomePath, pl)))
    for pl in plasmids:
        combined = f"{args.genome}.{pl}"
        refs.append((f"combined:{combined}", os.path.join(args.genomePath, combined)))

    failures = 0
    for label, path in refs:
        ok = has_bowtie2_index(path)
        status = "OK" if ok else "FAIL"
        severity = "INFO" if ok else "HARD"
        msg = (
            "Bowtie2 index present"
            if ok
            else f"Bowtie2 index missing or incomplete at {path}"
        )
        append_row_status(RULE_NAME, label, status, severity, msg, args.status_tsv)
        if not ok:
            failures += 1

    sys.exit(0 if failures == 0 else 2)


if __name__ == "__main__":
    main()
