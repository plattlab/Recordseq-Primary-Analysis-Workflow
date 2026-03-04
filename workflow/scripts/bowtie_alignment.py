# Tanmay Tanna, Florian Hugi
# 2026
# Aligns extracted spacers to genome and plasmid references using Bowtie2.
# Performs BAM sorting, indexing, and deduplication (optional).
# Used in rule: bowtie_alignment

import os
import argparse
from utilities import find_plasmid_reference, SE_reads_rmdup, execute_command


def truthy(x: str) -> bool:
    """
    Converts a string argument to a boolean value.
    """
    return str(x).lower() in {"1", "true", "t", "yes", "y"}


def ensure_umi_dirs(experiment: str):
    """
    Creates necessary directories for UMI-based processing outputs.
    """
    base = os.path.join(experiment, "outputs_umi")
    subdirs = [
        "spacers",
        "alignments",
        "alignments/mergedSams",
        "alignments/mergedBams",
        "alignments/genomeBams",
        "alignments/plasmidBams",
        "alignments/genomeFastas",
        "alignments/plasmidFastas",
        "countsMatrices",
    ]
    for sd in subdirs:
        os.makedirs(os.path.join(base, sd), exist_ok=True)


parser = argparse.ArgumentParser(description="Bowtie Alignment Script")

parser.add_argument("--threads", type=int, help="Number of threads")
parser.add_argument("--genomePath", type=str, help="Path to genome")
parser.add_argument("--genome", type=str, help="Genome name")
parser.add_argument("--experiment", type=str, help="Experiment path")
parser.add_argument("--scriptPath", type=str, help="Path to script")
parser.add_argument("--sample", type=str, help="Sample name")
parser.add_argument("--plasmidList", type=str, help="list of plasmids")
parser.add_argument("--umi", type=str, help="UMI")
parser.add_argument("--debug", type=str, help="Debug mode")
parser.add_argument(
    "--spacerFasta",
    type=str,
    required=True,
    help="Path to spacer FASTA (.unique.fasta or .all.fasta)",
)
parser.add_argument(
    "--skip-dedup",
    type=str,
    default="False",
    help="If true, skip post-alignment SE POS+len dedup",
)

args = parser.parse_args()

threads = args.threads
genomepath = args.genomePath
genome = args.genome
experiment = args.experiment
scriptpath = args.scriptPath
plasmidlist = args.plasmidList
sample = args.sample
umi = args.umi
debug = args.debug
plasmid = find_plasmid_reference(plasmidlist, sample, genomepath)
spacer_fasta = args.spacerFasta
skip_dedup = truthy(args.skip_dedup)

with open(f"{genomepath}/{genome}/{genome}.fasta", mode="r") as f:
    genomes = [
        line.strip().strip(">").split(" ")[0] for line in f if line.startswith(">")
    ]

if plasmid:
    with open(f"{genomepath}/{plasmid}/{plasmid}.fasta", mode="r") as f:
        plasmids = [
            line.strip().strip(">").split(" ")[0] for line in f if line.startswith(">")
        ]
    execute_command(
        f"bowtie2 -p {threads} --local -D 20 -R 3 -N 1 -L 20 -i S,1,0.50 "
        f"-f -x {genomepath}/{genome}.{plasmid}/{genome}.{plasmid} "
        f"-U {spacer_fasta} -S {experiment}/outputs/alignments/mergedSams/{sample}.all.sam"
    )
else:
    execute_command(
        f"bowtie2 -p {threads} --local -D 20 -R 3 -N 1 -L 20 -i S,1,0.50 "
        f"-f -x {genomepath}/{genome}/{genome} "
        f"-U {spacer_fasta} -S {experiment}/outputs/alignments/mergedSams/{sample}.all.sam"
    )

execute_command(
    f"samtools view -F 4 -h -o {experiment}/outputs/alignments/mergedSams/{sample}.sam "
    f"{experiment}/outputs/alignments/mergedSams/{sample}.all.sam"
)

if debug == "on":
    execute_command(
        f"samtools view -f 4 -o {experiment}/outputs/alignments/mergedSams/{sample}.unmapped.sam "
        f"{experiment}/outputs/alignments/mergedSams/{sample}.all.sam"
    )

do_rmdup = (umi != "on") and (not skip_dedup)
if do_rmdup:
    SE_reads_rmdup(
        str(experiment + "/outputs/alignments/mergedSams/" + sample + ".sam"),
        str(experiment + "/outputs/alignments/mergedSams/" + sample + ".rmdup.sam"),
    )
    sam_for_bam = f"{experiment}/outputs/alignments/mergedSams/{sample}.rmdup.sam"
else:
    sam_for_bam = f"{experiment}/outputs/alignments/mergedSams/{sample}.sam"

execute_command(
    f"samtools view -bS {sam_for_bam} "
    f"-o {experiment}/outputs/alignments/mergedBams/{sample}.merged.bam"
)

execute_command(
    f"samtools sort {experiment}/outputs/alignments/mergedBams/{sample}.merged.bam "
    f"-o {experiment}/outputs/alignments/mergedBams/{sample}.bam"
)

execute_command(
    f"samtools index {experiment}/outputs/alignments/mergedBams/{sample}.bam"
)

for gnm in genomes:
    execute_command(
        f"samtools view {experiment}/outputs/alignments/mergedBams/{sample}.bam {gnm} -b "
        f"> {experiment}/outputs/alignments/genomeBams/{sample}.{gnm}.bam"
    )

execute_command(
    f"samtools merge -o {experiment}/outputs/alignments/genomeBams/{sample}.bam "
    f" {experiment}/outputs/alignments/genomeBams/{sample}.*.bam"
)
execute_command(f"rm {experiment}/outputs/alignments/genomeBams/{sample}.*.bam")

if plasmid:
    for pls in plasmids:
        execute_command(
            f"samtools view {experiment}/outputs/alignments/mergedBams/{sample}.bam {pls} -b "
            f">> {experiment}/outputs/alignments/plasmidBams/{sample}.{pls}.bam"
        )
    execute_command(
        f"samtools merge -o {experiment}/outputs/alignments/plasmidBams/{sample}.bam "
        f" {experiment}/outputs/alignments/plasmidBams/{sample}.*.bam"
    )
    execute_command(f"rm {experiment}/outputs/alignments/plasmidBams/{sample}.*.bam")

    execute_command(
        f"samtools index {experiment}/outputs/alignments/plasmidBams/{sample}.bam"
    )

    execute_command(
        f"samtools fasta {experiment}/outputs/alignments/plasmidBams/{sample}.bam "
        f"-0 {experiment}/outputs/alignments/plasmidFastas/{sample}.fasta"
    )

execute_command(
    f"samtools index {experiment}/outputs/alignments/genomeBams/{sample}.bam"
)

execute_command(
    f"samtools fasta {experiment}/outputs/alignments/genomeBams/{sample}.bam "
    f"-0 {experiment}/outputs/alignments/genomeFastas/{sample}.fasta"
)

genomeFastaFile = experiment + "/outputs/alignments/genomeFastas/" + sample + ".fasta"
genomeCounts = 0
f = open(genomeFastaFile)
for line in f:
    if line.startswith(">"):
        genomeCounts += 1
f.close()
plasmidCounts = 0
if plasmid:
    plasmidFastaFile = (
        experiment + "/outputs/alignments/plasmidFastas/" + sample + ".fasta"
    )
    f = open(plasmidFastaFile)
    for line in f:
        if line.startswith(">"):
            plasmidCounts += 1
    f.close()
printCounts = (
    "printf "
    + str(sample)
    + "'\t'"
    + str(genomeCounts)
    + "'\t'"
    + str(plasmidCounts)
    + "'\n' >> "
    + experiment
    + "/outputs/countsMatrices/totalCounts.txt"
)
os.system(printCounts)

if umi == "on":
    ensure_umi_dirs(experiment)

    if any("umi" in s for s in os.listdir(experiment + "/outputs/spacers")):
        execute_command(
            f"mv {experiment}/outputs/spacers/*umi* {experiment}/outputs_umi/spacers/"
        )
    if plasmid:
        execute_command(
            f"bowtie2 -p {threads} --local -D 20 -R 3 -N 1 -L 20 "
            f"-i S,1,0.50 -f "
            f"-x {genomepath}/{genome}.{plasmid}/{genome}.{plasmid} "
            f"-U {experiment}/outputs_umi/spacers/{sample}.umi.fasta "
            f"-S {experiment}/outputs_umi/alignments/mergedSams/{sample}.all.sam"
        )
    if not plasmid:
        execute_command(
            f"bowtie2 -p {threads} --local -D 20 -R 3 -N 1 -L 20 "
            f"-i S,1,0.50 -f "
            f"-x {genomepath}/{genome}/{genome} "
            f"-U {experiment}/outputs_umi/spacers/{sample}.umi.fasta "
            f"-S {experiment}/outputs_umi/alignments/mergedSams/{sample}.all.sam"
        )

    execute_command(
        f"samtools view -F 4 -o {experiment}/outputs_umi/alignments/mergedSams/{sample}.sam "
        f"{experiment}/outputs_umi/alignments/mergedSams/{sample}.all.sam"
    )

    if debug == "on":
        execute_command(
            f"samtools view -f 4 -o {experiment}/outputs_umi/alignments/mergedSams/{sample}.unmapped.sam "
            f"{experiment}/outputs_umi/alignments/mergedSams/{sample}.all.sam"
        )

    execute_command(
        f"samtools view -bS {experiment}/outputs_umi/alignments/mergedSams/{sample}.all.sam "
        f"-o {experiment}/outputs_umi/alignments/mergedBams/{sample}.merged.bam"
    )

    execute_command(
        f"samtools sort {experiment}/outputs_umi/alignments/mergedBams/{sample}.merged.bam "
        f"-o {experiment}/outputs_umi/alignments/mergedBams/{sample}.bam"
    )

    execute_command(
        f"samtools index {experiment}/outputs_umi/alignments/mergedBams/{sample}.bam"
    )

    for gnm in genomes:
        execute_command(
            f"samtools view {experiment}/outputs_umi/alignments/mergedBams/{sample}.bam "
            f"{gnm} -b > {experiment}/outputs_umi/alignments/genomeBams/{sample}.{gnm}.bam"
        )

    execute_command(
        f"samtools merge -o {experiment}/outputs_umi/alignments/genomeBams/{sample}.bam "
        f" {experiment}/outputs_umi/alignments/genomeBams/{sample}.*.bam"
    )
    execute_command(f"rm {experiment}/outputs_umi/alignments/genomeBams/{sample}.*.bam")

    if plasmid:
        for pls in plasmids:
            execute_command(
                f"samtools view {experiment}/outputs_umi/alignments/mergedBams/{sample}.bam "
                f"{pls} -b > {experiment}/outputs_umi/alignments/plasmidBams/{sample}.{pls}.bam"
            )
        execute_command(
            f"samtools merge -o {experiment}/outputs_umi/alignments/plasmidBams/{sample}.bam "
            f" {experiment}/outputs_umi/alignments/plasmidBams/{sample}.*.bam"
        )
        execute_command(
            f"rm {experiment}/outputs_umi/alignments/plasmidBams/{sample}.*.bam"
        )

        execute_command(
            f"samtools index {experiment}/outputs_umi/alignments/plasmidBams/{sample}.bam"
        )

        execute_command(
            f"samtools fasta {experiment}/outputs_umi/alignments/plasmidBams/{sample}.bam "
            f"-0 {experiment}/outputs_umi/alignments/plasmidFastas/{sample}.fasta"
        )

    execute_command(
        f"samtools index {experiment}/outputs_umi/alignments/genomeBams/{sample}.bam"
    )

    execute_command(
        f"samtools fasta {experiment}/outputs_umi/alignments/genomeBams/{sample}.bam "
        f"-0 {experiment}/outputs_umi/alignments/genomeFastas/{sample}.fasta"
    )

    genomeFastaFile = (
        experiment + "/outputs_umi/alignments/genomeFastas/" + sample + ".fasta"
    )
    with open(genomeFastaFile) as f:
        genomeCounts = sum(1 for line in f if line.startswith(">"))

    plasmidCounts = 0
    if plasmid:
        plasmidFastaFile = (
            experiment + "/outputs_umi/alignments/plasmidFastas/" + sample + ".fasta"
        )
        with open(plasmidFastaFile) as f:
            plasmidCounts = sum(1 for line in f if line.startswith(">"))

    printCounts = f"printf '{sample}\t{genomeCounts}\t{plasmidCounts}\n' >> {experiment}/outputs_umi/countsMatrices/totalCounts.txt"
    os.system(printCounts)
