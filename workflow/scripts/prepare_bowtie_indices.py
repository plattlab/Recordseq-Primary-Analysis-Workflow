# Tanmay Tanna, Florian Hugi
# 2026
# Prepares the genome directory by organizing FASTA files and building Bowtie2 indices.
# Used in rule: prepare_bowtie_indices
import os
import argparse
from utilities import prepare_genome_directory


def touch(path: str):
    """
    Creates an empty file (or updates timestamp) to serve as a flag.
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("ok\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--genomePath", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--plasmids", required=False, default="")
    p.add_argument(
        "--sentinels",
        required=True,
        nargs="+",
        help="Paths to sentinel .ok files to touch on success",
    )
    args = p.parse_args()

    genome_folder = os.path.join(args.genomePath, args.genome)

    plasmid_names = (
        [s.strip() for s in args.plasmids.split(",") if s.strip()]
        if args.plasmids
        else []
    )
    plasmid_folders = [os.path.join(args.genomePath, p) for p in plasmid_names]

    prepare_genome_directory(genome_folder, plasmid_folders, args.genomePath)

    for s in args.sentinels:
        touch(s)


if __name__ == "__main__":
    main()
