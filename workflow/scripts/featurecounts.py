# Tanmay Tanna, Florian Hugi
# 2026
# This script runs featureCounts to generate count matrices for genome and plasmid alignments.
# It handles UMI-deduplicated and raw reads, as well as TU-based counting if enabled.
# Used in rules: featurecounts

from utilities import execute_command, execute_command_argv, find_plasmid_reference, gff_with_feature_ids
import argparse
import os
from collections import defaultdict
import pandas as pd


def run_featurecounts(annotation, feature, feature_id, bams, out_txt, threads, fraction=False):
    """
    Runs featureCounts on `bams` and rewrites `out_txt` without featureCounts'
    comment line and with sample names as column names.

    The command is an argv list, not a shell string: a shell command is a
    single argument, capped at 128 KiB on Linux, which the BAM paths of a
    ~1000-sample run exceed.
    """
    annotation = gff_with_feature_ids(
        annotation, feature, feature_id, os.path.join(experiment, "intermediates", "gff")
    )
    cmd = ["featureCounts", "-M", "-O"]
    if fraction:
        cmd.append("--fraction")
    cmd += ["-s", "0", "-T", str(threads), "-t", feature, "-g", feature_id,
            "-a", annotation, "-o", out_txt]
    execute_command_argv(cmd + list(bams))

    with open(out_txt) as f:
        lines = f.readlines()[1:]  # drop the "# Program:featureCounts ..." line
    columns = lines[0].rstrip("\n").split("\t")
    columns = columns[:6] + [os.path.basename(c)[: -len(".bam")] for c in columns[6:]]
    lines[0] = "\t".join(columns) + "\n"
    with open(out_txt, "w") as f:
        f.writelines(lines)


def sample_bams(folder, required):
    """
    BAM paths of this run's samples in `folder`, in sample order. Listing the
    folder instead would also count BAMs of samples that are no longer part
    of the run and leftovers of crashed runs.
    """
    bams = [os.path.join(folder, f"{s}.bam") for s in samples]
    missing = [b for b in bams if not os.path.exists(b)]
    if missing and required:
        raise SystemExit("BAM files missing: " + ", ".join(missing))
    for b in missing:
        print(f"Warning: {b} not found; that sample is left out of this matrix.")
    return [b for b in bams if os.path.exists(b)]


parser = argparse.ArgumentParser(description="Process some inputs.")

parser.add_argument("--threads", type=int, help="Number of threads")
parser.add_argument("--genomePath", type=str, help="Path to genome")
parser.add_argument("--genome", type=str, help="Genome name")
parser.add_argument("--experiment", type=str, help="Experiment path")
parser.add_argument("--scriptPath", type=str, help="Path to script")
parser.add_argument("--plasmidList", type=str, help="list of plasmids")
parser.add_argument("--umi", type=str, help="UMI")
parser.add_argument("--TU", type=str, help="transcriptional unit-based counting")
parser.add_argument(
    "--TUVersion", type=str, help="transcription unit reference version"
)
parser.add_argument(
    "--genomeFeature", type=str, help="feature to count in genome GFF3 file"
)
parser.add_argument(
    "--plasmidFeature", type=str, help="feature to count in plasmid GFF3 file"
)
parser.add_argument(
    "--genomeFeatureID", type=str, help="ID of feature to count in genome GFF3 file"
)
parser.add_argument(
    "--plasmidFeatureID", type=str, help="ID of feature to count in plasmid GFF3 file"
)

parser.add_argument(
    "--samplesFile",
    type=str,
    required=True,
    help="file with the names of this run's samples, one per line",
)
args = parser.parse_args()

threads = args.threads
genomepath = args.genomePath
genome = args.genome
experiment = args.experiment
scriptpath = args.scriptPath
plasmids = args.plasmidList
umi = args.umi
TU = args.TU
TUVersion = args.TUVersion
genomeFeature = args.genomeFeature
plasmidFeature = args.plasmidFeature
genomeFeatureID = args.genomeFeatureID
plasmidFeatureID = args.plasmidFeatureID
with open(args.samplesFile) as f:
    samples = [line.strip() for line in f if line.strip()]

if TU == "on":
    if not os.path.exists(
        genomepath + "/" + genome + "/" + genome + "_" + TUVersion + "_TU.gff3"
    ):
        print(
            "TU-based counting is on, but no TU file found. Proceeding with only gene-based counting."
        )
        TU = "off"

uniquegenomebams = sample_bams(experiment + "/outputs/alignments/genomeBams", required=True)

if "on" in umi:
    umigenomebams = sample_bams(experiment + "/outputs_umi/alignments/genomeBams", required=False)

    run_featurecounts(
        f"{genomepath}/{genome}/{genome}.gff3", genomeFeature, genomeFeatureID,
        umigenomebams, f"{experiment}/outputs_umi/countsMatrices/genomeCounts.txt", threads,
    )

    if TU == "on":
        run_featurecounts(
            f"{genomepath}/{genome}/{genome}_{TUVersion}_TU.gff3", "TU", "ID",
            umigenomebams, f"{experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt", threads,
            fraction=True,
        )

if os.path.exists(experiment + "/outputs/spacers/contaminationStats.txt"):
    os.rename(
        experiment + "/outputs/spacers/contaminationStats.txt",
        experiment + "/outputs/countsMatrices/contaminationStats.txt",
    )
if os.path.exists(experiment + "/outputs/spacers/summaryStats.txt"):
    ss = pd.read_csv(experiment + "/outputs/spacers/summaryStats.txt", sep="\t")
    tc = pd.read_csv(experiment + "/outputs/countsMatrices/totalCounts.txt", sep="\t")
    output_file = experiment + "/outputs/countsMatrices/summaryStats.txt"
tempuniqueplasmidbams = sample_bams(experiment + "/outputs/alignments/plasmidBams", required=False)

if not tempuniqueplasmidbams:
    for dir_name in os.listdir(experiment + "/outputs/alignments"):
        if "plasmid" in dir_name:
            dir_path = os.path.join(experiment + "/outputs/alignments", dir_name)
            if os.path.isdir(dir_path) and not os.listdir(dir_path):
                os.rmdir(dir_path)

    tc = tc.loc[:, ~tc.columns.str.contains("plasmidCounts")]
    merged_df = pd.merge(ss, tc, on=ss.columns[0])
    if os.path.exists(experiment + "/outputs/spacers/summaryStats.txt"):
        if not os.path.exists(output_file):
            merged_df.to_csv(output_file, sep="\t", index=False)
        if os.path.exists(output_file):
            merged_df.to_csv(output_file, sep="\t", index=False, mode="a", header=False)
            os.remove(experiment + "/outputs/spacers/summaryStats.txt")
            os.remove(experiment + "/outputs/countsMatrices/totalCounts.txt")

if tempuniqueplasmidbams:
    merged_df = pd.merge(ss, tc, on=ss.columns[0])
    if os.path.exists(experiment + "/outputs/spacers/summaryStats.txt"):
        if not os.path.exists(output_file):
            merged_df.to_csv(output_file, sep="\t", index=False)
        if os.path.exists(output_file):
            merged_df.to_csv(output_file, sep="\t", index=False, mode="a", header=False)
            os.remove(experiment + "/outputs/spacers/summaryStats.txt")
            os.remove(experiment + "/outputs/countsMatrices/totalCounts.txt")

    # group BAMs by the plasmid reference each sample was aligned to
    uniqueplasmidbams = defaultdict(list)
    for bam in tempuniqueplasmidbams:
        sample = os.path.basename(bam)[: -len(".bam")]
        uniqueplasmidbams[find_plasmid_reference(plasmids, sample, genomepath)].append(bam)

    umiplasmidbams = defaultdict(list)
    if "on" in umi:
        for bam in sample_bams(experiment + "/outputs_umi/alignments/plasmidBams", required=False):
            sample = os.path.basename(bam)[: -len(".bam")]
            umiplasmidbams[find_plasmid_reference(plasmids, sample, genomepath)].append(bam)

    for plasmid, bams in uniqueplasmidbams.items():
        run_featurecounts(
            f"{genomepath}/{plasmid}/{plasmid}.gff3", plasmidFeature, plasmidFeatureID,
            bams, f"{experiment}/outputs/countsMatrices/{plasmid}.txt", threads,
        )

    for plasmid, bams in umiplasmidbams.items():
        run_featurecounts(
            f"{genomepath}/{plasmid}/{plasmid}.gff3", plasmidFeature, plasmidFeatureID,
            bams, f"{experiment}/outputs_umi/countsMatrices/{plasmid}.txt", threads,
        )

execute_command(
    f"awk '!a[$0]++' {output_file} > {experiment}/outputs/countsMatrices/summaryStats.tmp.txt && \
                mv {experiment}/outputs/countsMatrices/summaryStats.tmp.txt {experiment}/outputs/countsMatrices/summaryStats.txt"
)

if TU == "on":
    run_featurecounts(
        f"{genomepath}/{genome}/{genome}_{TUVersion}_TU.gff3", "TU", "ID",
        uniquegenomebams, f"{experiment}/outputs/countsMatrices/genomeCounts_TU.txt", threads,
        fraction=True,
    )

run_featurecounts(
    f"{genomepath}/{genome}/{genome}.gff3", genomeFeature, genomeFeatureID,
    uniquegenomebams, f"{experiment}/outputs/countsMatrices/genomeCounts.txt", threads,
)
