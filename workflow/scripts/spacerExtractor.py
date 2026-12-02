# Tanmay Tanna, Florian Hugi
# 2026
# Extracts spacer sequences from FASTA files based on flanking patterns.
# Supports LBC and UMI processing.
# Used in rule: spacer_extractor

import sys
import argparse
import collections
from utilities import PatternBoundExtractor, identify_lbc

parser = argparse.ArgumentParser()

optional = parser._action_groups.pop()
required = parser.add_argument_group("required arguments")

required.add_argument("-p", "--inFile", help="path to .fasta file.", dest="file_inFile")
required.add_argument(
    "-o", "--outPath", help="path to output directory.", dest="path_outPath"
)
required.add_argument(
    "-d1", "--drOne", help="first partial CRISPR repeat ", dest="dr_sequence1"
)
required.add_argument(
    "-d2", "--drTwo", help="second partial CRISPR repeat ", dest="dr_sequence2"
)
required.add_argument(
    "-df", "--drFull", help="second partial CRISPR repeat ", dest="dr_sequenceFull"
)

optional.add_argument(
    "-u", "--UMI", help="UMIs set on or off", dest="UMI_status", default="off"
)
optional.add_argument(
    "-minLen",
    "--minLength",
    help="minimum read length to consider",
    dest="min_read_length",
    type=int,
    default=20,
)
optional.add_argument(
    "-maxLen",
    "--maxLength",
    help="maximum read length to consider",
    dest="max_read_length",
    type=int,
    default=180,
)
optional.add_argument(
    "-l", "--LBC", help="library identifier ", dest="LBC", default="auto"
)
optional.add_argument(
    "-t", "--UMIlength", help="length of UMIs", dest="UMI_length", type=int, default=10
)
optional.add_argument(
    "-s",
    "--outName",
    help="path to output directory.",
    dest="file_outName",
    default="null",
)
optional.add_argument(
    "-a",
    help="Number of allowed mismatches in the first partial CRISPR repeat. Default=2",
    type=int,
    dest="m1",
    default=2,
)
optional.add_argument(
    "-b",
    help="Number of allowed mismatches in the second partial CRISPR repeat. Default=1",
    type=int,
    dest="m2",
    default=1,
)
optional.add_argument(
    "-m", help="Minimum spacer size. Default=20", type=int, dest="min", default=20
)
optional.add_argument(
    "-n", help="Maximum spacer size. Default=60", type=int, dest="max", default=75
)
optional.add_argument(
    "-sMin",
    help="Minimum stagger length according to primer design. Default=0",
    type=int,
    dest="min_stagger",
    default=0,
)
optional.add_argument(
    "-sMax",
    help="Maximum stagger length according to primer design. Default=8",
    type=int,
    dest="max_stagger",
    default=8,
)
optional.add_argument(
    "--infoFile",
    help="generate files with GC content and length info for spacers",
    dest="infoFile",
    default="off",
)
optional.add_argument(
    "-multi",
    "--multiSpacerRequireLBC",
    help="require LBC presence in reads with multiple spacers",
    dest="multi_spacer_require_LBC",
    default="on",
)
optional.add_argument(
    "-max",
    "--maxExpectedSpacersPerRead",
    help="maximum expected spacers per read",
    type=int,
    dest="max_expected_spacers_per_read",
    default=2,
)
optional.add_argument(
    "-w",
    "--wastedReads",
    help="output reads without LBC and with LBC but without spacers",
    dest="waste",
    default="off",
)

parser._action_groups.append(optional)
args = parser.parse_args()

DR1Mismatch = int(args.m1)
DR2Mismatch = int(args.m2)

minSpacer = int(args.min)
maxSpacer = int(args.max)
inFile = str(args.file_inFile)
outPath = str(args.path_outPath) + "/"
outName = str(args.file_outName)
firstRepeat = str(args.dr_sequence1)
secondRepeat = str(args.dr_sequence2)
fullRepeat = str(args.dr_sequenceFull)
UMI_status = str(args.UMI_status)
LBC = str(args.LBC)
UMI_length = int(args.UMI_length)
min_read_length = int(args.min_read_length)
max_read_length = int(args.max_read_length)
minStagger = int(args.min_stagger)
maxStagger = int(args.max_stagger)
waste = args.waste == "on"
multi_spacer_require_LBC = str(args.multi_spacer_require_LBC)
max_expected_spacers_per_read = int(args.max_expected_spacers_per_read)
infoFile = args.infoFile == "on"
if outName == "null" or outName is None:
    outName = inFile.split("/")[-1]
if outName.endswith(".fasta"):
    outName = outName[:-6]

Match = collections.namedtuple("Match", ["start", "end", "dist"])

if LBC == "auto":
    LBC = identify_lbc(
        firstRepeat, fullRepeat, inFile, outPath + "/" + outName + ".LBC.txt"
    )
    if not LBC:
        sys.exit(
            "No LBC found in reads. Please provide LBC sequence or check input file."
        )

if UMI_status == "on":
    umis_used = True
else:
    umis_used = False
if multi_spacer_require_LBC == "off":
    keep_multiple_without_LBC = True
else:
    keep_multiple_without_LBC = False

# infoFile and waste are already booleans (args.* == "on" above); comparing
# them with "on" again was always False, so these outputs were never written.
output_info_file = infoFile
output_waste_reads = waste


extractor = PatternBoundExtractor(
    pattern1=firstRepeat,
    pattern2=secondRepeat,
    minReadLength=min_read_length,
    maxReadLength=max_read_length,
    max_sequences_per_read=max_expected_spacers_per_read,
    patternfull=fullRepeat,
    lbc=LBC,
    umis_used=umis_used,
    umi_length=UMI_length,
    pattern1_Mismatch=DR1Mismatch,
    pattern2_Mismatch=DR2Mismatch,
    min_stagger=minStagger,
    max_stagger=maxStagger,
)

extractor.process_fasta(
    fasta_path=inFile,
    keep_multiple_without_LBC=keep_multiple_without_LBC,
    output_waste_reads=output_waste_reads,
    output_info_file=output_info_file,
    outPath=outPath,
    outName=outName,
)
