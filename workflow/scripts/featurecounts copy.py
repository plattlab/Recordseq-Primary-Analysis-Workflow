# Tanmay Tanna, Florian Hugi
# 2026
# This script runs featureCounts to generate count matrices for genome and plasmid alignments.
# It handles UMI-deduplicated and raw reads, as well as TU-based counting if enabled.
# Used in rules: featurecounts

from utilities import execute_command, find_plasmid_reference
import argparse
import os
import fnmatch
import pandas as pd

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

if TU == "on":
    if not os.path.exists(
        genomepath + "/" + genome + "/" + genome + "_" + TUVersion + "_TU.gff3"
    ):
        print(
            "TU-based counting is on, but no TU file found. Proceeding with only gene-based counting."
        )
        TU = "off"

uniquegenomebams = " ".join(
    [
        experiment + "/outputs/alignments/genomeBams/" + f
        for f in os.listdir(experiment + "/outputs/alignments/genomeBams")
        if fnmatch.fnmatch(f, "*.bam")
    ]
)

if "on" in umi:
    umigenomebams = " ".join(
        [
            experiment + "/outputs_umi/alignments/genomeBams/" + f
            for f in os.listdir(experiment + "/outputs_umi/alignments/genomeBams")
            if fnmatch.fnmatch(f, "*.bam")
        ]
    )

    execute_command(
        f"featureCounts -M -O -s 0 -T {threads} -t {genomeFeature} "
        f"-g {genomeFeatureID} -a {genomepath}/{genome}/{genome}.gff3 "
        f"-o {experiment}/outputs_umi/countsMatrices/genomeCounts.txt {umigenomebams}"
    )

    execute_command(
        f"tail -n +2 {experiment}/outputs_umi/countsMatrices/genomeCounts.txt > \
                    {experiment}/outputs_umi/countsMatrices/genomeCounts.tmp.txt && \
                    mv {experiment}/outputs_umi/countsMatrices/genomeCounts.tmp.txt  \
                    {experiment}/outputs_umi/countsMatrices/genomeCounts.txt"
    )
    string = experiment + "/outputs_umi/alignments/genomeBams/"
    string = string.replace("/", "\/")
    execute_command(
        f'sed -i -e "s/{string}//g" {experiment}/outputs_umi/countsMatrices/genomeCounts.txt'
    )
    execute_command(
        f"sed -i -e 's/.bam//g' {experiment}/outputs_umi/countsMatrices/genomeCounts.txt"
    )

    if TU == "on":
        execute_command(
            f"featureCounts -M -O --fraction -s 0 -T {threads} -t TU -g ID \
                        -a {genomepath}/{genome}/{genome}_{TUVersion}_TU.gff3 \
                        -o {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt {umigenomebams}"
        )
        execute_command(
            f"tail -n +2 {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt > \
                        {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.tmp.txt && \
                        mv {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.tmp.txt \
                        {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt"
        )
        string = experiment + "/outputs_umi/alignments/genomeBams/"
        string = string.replace("/", "\/")
        execute_command(
            f'sed -i -e "s/{string}//g" {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt'
        )
        execute_command(
            f'sed -i -e "s/.bam//g" {experiment}/outputs_umi/countsMatrices/genomeCounts_TU.txt'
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
tempuniqueplasmidbams = [
    f
    for f in os.listdir(experiment + "/outputs/alignments/plasmidBams")
    if fnmatch.fnmatch(f, "*.bam")
]

if not tempuniqueplasmidbams:
    for dir_name in os.listdir(experiment + "/outputs/alignments"):
        if "plasmid" in dir_name:
            dir_path = os.path.join(experiment + "/outputs/alignments", dir_name)
            if os.path.isdir(dir_path):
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

    uniqueplasmidbams = dict()
    if "on" in umi:
        tempumiplasmidbams = [
            f
            for f in os.listdir(experiment + "/outputs_umi/alignments/plasmidBams")
            if fnmatch.fnmatch(f, "*.bam")
        ]
        umiplasmidbams = dict()

    for bamfile in tempuniqueplasmidbams:
        plasmid = find_plasmid_reference(plasmids, bamfile, genomepath)
        if plasmid not in uniqueplasmidbams:
            uniqueplasmidbams[plasmid] = [
                experiment + "/outputs/alignments/plasmidBams/" + bamfile
            ]
        else:
            uniqueplasmidbams[plasmid].append(
                experiment + "/outputs/alignments/plasmidBams/" + bamfile
            )

        if "on" in umi:
            for bamfile in tempumiplasmidbams:
                plasmid = find_plasmid_reference(plasmids, bamfile, genomepath)
                if plasmid not in umiplasmidbams:
                    umiplasmidbams[plasmid] = [
                        experiment + "/outputs_umi/alignments/plasmidBams/" + bamfile
                    ]
                else:
                    umiplasmidbams[plasmid].append(
                        experiment + "/outputs_umi/alignments/plasmidBams/" + bamfile
                    )

    for plasmid in uniqueplasmidbams:
        plasmidbams = " ".join(uniqueplasmidbams[plasmid])
        execute_command(
            f"featureCounts -M -O -s 0 -T {threads} -t {plasmidFeature} -g {plasmidFeatureID} \
                        -a {genomepath}/{plasmid}/{plasmid}.gff3 \
                        -o {experiment}/outputs/countsMatrices/{plasmid}.txt {plasmidbams}"
        )
        execute_command(
            f"tail -n +2 {experiment}/outputs/countsMatrices/{plasmid}.txt > \
                        {experiment}/outputs/countsMatrices/{plasmid}.tmp.txt && \
                        mv {experiment}/outputs/countsMatrices/{plasmid}.tmp.txt  \
                        {experiment}/outputs/countsMatrices/{plasmid}.txt"
        )
        string = experiment + "/outputs/alignments/plasmidBams/"
        string = string.replace("/", "\/")
        execute_command(
            f'sed -i -e "s/{string}//g" {experiment}/outputs/countsMatrices/{plasmid}.txt'
        )
        execute_command(
            f'sed -i -e "s/.bam//g" {experiment}/outputs/countsMatrices/{plasmid}.txt'
        )
    if "on" in umi:
        for plasmid in umiplasmidbams:
            plasmidbams_umi = " ".join(umiplasmidbams[plasmid])
            execute_command(
                f"featureCounts -M -O -s 0 -T {threads} -t {plasmidFeature} -g {plasmidFeatureID} \
                            -a {genomepath}/{plasmid}/{plasmid}.gff3 \
                            -o {experiment}/outputs_umi/countsMatrices/{plasmid}.txt {plasmidbams_umi}"
            )
            execute_command(
                f"tail -n +2 {experiment}/outputs_umi/countsMatrices/{plasmid}.txt > \
                            {experiment}/outputs_umi/countsMatrices/{plasmid}.tmp.txt && \
                            mv {experiment}/outputs_umi/countsMatrices/{plasmid}.tmp.txt  \
                            {experiment}/outputs_umi/countsMatrices/{plasmid}.txt"
            )
            string = experiment + "/outputs_umi/alignments/plasmidBams/"
            string = string.replace("/", "\/")
            execute_command(
                f'sed -i -e "s/{string}//g" {experiment}/outputs_umi/countsMatrices/{plasmid}.txt'
            )
            execute_command(
                f'sed -i -e "s/.bam//g" {experiment}/outputs_umi/countsMatrices/{plasmid}.txt'
            )

execute_command(
    f"awk '!a[$0]++' {output_file} > {experiment}/outputs/countsMatrices/summaryStats.tmp.txt && \
                mv {experiment}/outputs/countsMatrices/summaryStats.tmp.txt {experiment}/outputs/countsMatrices/summaryStats.txt"
)

if TU == "on":
    execute_command(
        f"featureCounts -M -O --fraction -s 0 -T {threads} -t TU -g ID \
                    -a {genomepath}/{genome}/{genome}_{TUVersion}_TU.gff3 \
                    -o {experiment}/outputs/countsMatrices/genomeCounts_TU.txt {uniquegenomebams}"
    )
    execute_command(
        f"tail -n +2 {experiment}/outputs/countsMatrices/genomeCounts_TU.txt > \
                    {experiment}/outputs/countsMatrices/genomeCounts_TU.tmp.txt && \
                    mv {experiment}/outputs/countsMatrices/genomeCounts_TU.tmp.txt \
                    {experiment}/outputs/countsMatrices/genomeCounts_TU.txt"
    )
    string = experiment + "/outputs/alignments/genomeBams/"
    string = string.replace("/", "\/")
    execute_command(
        f'sed -i -e "s/{string}//g" {experiment}/outputs/countsMatrices/genomeCounts_TU.txt'
    )
    execute_command(
        f'sed -i -e "s/.bam//g" {experiment}/outputs/countsMatrices/genomeCounts_TU.txt'
    )


execute_command(
    f"featureCounts -M -O -s 0 -T {threads} -t {genomeFeature} -g {genomeFeatureID}  \
                -a {genomepath}/{genome}/{genome}.gff3 \
                -o {experiment}/outputs/countsMatrices/genomeCounts.txt {uniquegenomebams}"
)
execute_command(
    f"tail -n +2 {experiment}/outputs/countsMatrices/genomeCounts.txt > \
                {experiment}/outputs/countsMatrices/genomeCounts.tmp.txt && \
                mv {experiment}/outputs/countsMatrices/genomeCounts.tmp.txt  \
                {experiment}/outputs/countsMatrices/genomeCounts.txt"
)
string = experiment + "/outputs/alignments/genomeBams/"
string = string.replace("/", "\/")
execute_command(
    f'sed -i -e "s/{string}//g" {experiment}/outputs/countsMatrices/genomeCounts.txt'
)
execute_command(
    f'sed -i -e "s/.bam//g" {experiment}/outputs/countsMatrices/genomeCounts.txt'
)
