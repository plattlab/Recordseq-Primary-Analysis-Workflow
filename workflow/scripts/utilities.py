# Tanmay Tanna, Florian Hugi
# 2026
# This script contains utility functions used throughout the Record-seq pipeline, 
# including lane merging, path creation, and sequence extraction classes.
# Used in rules: merge_lanes, create_paths, spacer_extractor, bowtie_alignment

import collections
from collections import defaultdict
import csv
import re
import os
import subprocess
from collections import Counter

# Defined once: creating it per read in editSpacer_WFA took over half the extraction time.
Match = collections.namedtuple("Match", ["start", "end", "dist"])


class PatternBoundExtractor:
    # Florian Hugi 2025
    """
    A class for extracting, aligning, and analyzing DNA or RNA sequences flanked by defined patterns from FASTA files.

    This class provides a framework to process reads by identifying specific sequence patterns,
    performing alignments with a quasi-local implementation of WFA2 alignment, and extracting
    sequences that match specified constraints. The extracted sequences can be stored, counted,
    and optionally filtered based on the presence of a leader barcode (LBC)
    sequences. Additionally, this class supports handling unique molecular identifiers (UMIs).

    Key functionalities:
    - Identifies sequence patterns within reads and extracts subsequences flanked by patterns.
    - Supports exact matching of patterns and alignement (WFA) if necessary.
    - Manages UMIs and tracks unique read-UMI combinations.
    - Allows configuration of minimum/maximum sequence lengths and mismatch tolerance.
    - Writes extracted sequences to separate FASTA files for unique, multi-sequence, and UMI-based acquisitions.
    - Outputs summary statistics.

    Example usage:
    ```
    extractor = PatternBoundExtractor(pattern1="ATG", pattern2="TGA", minReadLength=100, maxReadLength=500)
    extractor.process_fasta("input.fasta", outPath="output/", umis_used=True)
    ```
    """

    Match = collections.namedtuple("Match", ["start", "end", "dist"])

    def __init__(
        self,
        pattern1,
        pattern2,
        minReadLength,
        maxReadLength,
        max_sequences_per_read=1,
        patternfull=None,
        **kwargs,
    ):
        """
        Initializes the PatternBoundExtractor class with alignment parameters.

        Parameters:
        - pattern1 (str): The sequence pattern for the first alignment target.
        - pattern2 (str): The sequence pattern for the second alignment target.
        - minReadLength (int): Minimum length of each read to process.
        - maxReadLength (int): Maximum length of each read to process.
        - max_sequences_per_read (int, optional): Maximum number of sequences to extract per read.
        - patternfull (str, optional): The full pattern sequence used for alignment in multi-sequence reads.

        Keyword arguments (**kwargs):
        - lbc (str): Barcode sequence, if present.
        - umis_used (bool): If True, UMI sequences are expected.
        - umi_length (int): Length of the UMI sequence.
        - min_length (int): Minimum extracted sequence length.
        - max_length (int): Maximum extracted sequence length.
        - pattern1_Mismatch (int): Mismatch tolerance for pattern1.
        - pattern2_Mismatch (int): Mismatch tolerance for pattern2.
        """
        self.lbc = kwargs.get("lbc", None)
        self.umis_used = kwargs.get("umis_used", False)
        self.umi_length = kwargs.get("umi_length", 10)
        self.minReadLength = minReadLength
        self.maxReadLength = maxReadLength
        self.pattern1 = pattern1
        self.pattern2 = pattern2
        self.patternfull = patternfull
        self.max_sequences_per_read = max_sequences_per_read
        self.min_length = kwargs.get("min_length", 20)
        self.max_length = kwargs.get("max_length", 75)
        self.pattern1_Mismatch = kwargs.get("pattern1_Mismatch", 2)
        self.pattern2_Mismatch = kwargs.get("pattern2_Mismatch", 1)

        if max_sequences_per_read > 1 and patternfull is None:
            raise ValueError(
                "Patternfull must be specified when max_sequences_per_read > 1."
            )

        if self.lbc is not None:
             self.LBC_aligner_dict = construct_aligners(
                 self.lbc, minReadLength, maxReadLength
             )

        self.aligner_dict_1 = construct_aligners(pattern1, minReadLength, maxReadLength)
        self.aligner_dict_2 = construct_aligners(pattern2, minReadLength, maxReadLength)
        if patternfull:
            self.patternfull_aligner_dict = construct_aligners(
                patternfull, minReadLength, maxReadLength
            )

    def process_fasta(self, fasta_path, **kwargs):
        """
        Processes a FASTA file to identify, align, and extract sequence patterns.

        Parameters:
        - fasta_path (str): Path to the FASTA file.

        Keyword arguments (**kwargs):
        - outPath (str): Output directory path. Defaults to the directory of fasta_path.
        - outName (str): Base name for output files. Defaults to the FASTA file name.
        - keep_multiple_without_LBC (bool): If True, keeps reads with multiple spacers without an LBC.
        - output_waste_reads (bool): If True, saves reads that fail processing.
        - output_info_file (bool): If True, generates an output info file.
        - return_stats (bool): If True, outputs processing statistics.
        """

        self.return_stats = kwargs.get("return_stats", True)

        ext = os.path.splitext(fasta_path)[1].lower()
        if ext not in (".fasta", ".fa"):
            raise ValueError("Input file must be in FASTA format.")

        outPath = kwargs.get("outPath", os.path.dirname(fasta_path) + "/")
        outName = kwargs.get(
            "outName", os.path.splitext(os.path.basename(fasta_path))[0]
        )
        self.keep_multiple_without_LBC = kwargs.get("keep_multiple_without_LBC", False)
        self.output_waste_reads = kwargs.get("output_waste_reads", False)
        self.output_info_file = kwargs.get("output_info_file", False)

        if self.output_waste_reads and self.lbc is None:
            raise ValueError("Waste reads can only be output if an LBC is specified.")

        self.initialize_outputs(outPath, outName)
        self.F = open(fasta_path, mode="r")

        self.analized_counter_2 = 0
        self.analized_counter_1 = 0
        self.anal_but_no_spacer = 0
        self.anal_and_spacer = 0
        self.lbc_matched = 0
        self.lbc_aligned = 0
        self.lbc_not_found = 0

        for L in self.F:
            if ">" in L:
                readName = L.strip()
                self.rawReads += 1
                continue
            L = L.strip()

            if len(L) < self.minReadLength or len(L) > self.maxReadLength:
                continue

            self.UMI_present = False

            if self.lbc is None:
                self.extract_sequences(L, readName)

            elif self.lbc is not None and self.max_sequences_per_read == 1:
                analyze_read = self.check_LBC(L)
                if analyze_read:
                    self.analized_counter_1 += 1
                    self.extract_sequences(L, readName)
                else:
                    if self.return_stats and self.lbc is not None:
                        self.nonLBCReads += 1
                    if self.output_waste_reads:
                        self.W1.write(readName + "\n" + L + "\n")

            elif self.lbc is not None and self.max_sequences_per_read > 1:
                self.extract_sequences(L, readName, LBC_check=True)

        self.write_unique_sequences_to_fasta()
        if self.umis_used:
            self.write_UMIs_to_fasta_and_txt(outName)

        self.K.close()
        print("all. fasta closed")

        if os.path.exists(outPath + outName + ".all.fasta"):
            print("all. fasta exists")
        else:
            print("all. fasta does not exist")
        self.G.close()
        self.F.close()

        if self.return_stats:
            self.SS.write(
                str(outName)
                + "\t"
                + str(self.rawReads)
                + "\t"
                + str(self.nonLBCReads)
                + "\t"
                + str(self.sequenceReads)
                + "\t"
                + str(len(self.D.keys()))
                + "\t"
                + str(self.multisequenceReads)
                + "\n"
            )
            self.SS.close()

        if self.output_info_file:
            self.GC.close()

        if self.max_sequences_per_read > 1 and self.patternfull is not None:
            self.I.close()
        if self.output_waste_reads:
            self.W1.close()
            self.W2.close()

        print("Finished processing fasta file: ", outName)
        print("analyzed counter 1: ", self.analized_counter_1)
        print("analyzed counter 2: ", self.analized_counter_2)
        print("anal but no spacer: ", self.anal_but_no_spacer)
        print(" anal and spacer: ", self.anal_and_spacer)
        print("lbc_matched: ", self.lbc_matched)
        print("lbc_aligned: ", self.lbc_aligned)
        print("lbc_not_found: ", self.lbc_not_found)
        print("LBC matched + LBC aligned ", self.lbc_matched + self.lbc_aligned)
        return

    def extract_sequences(self, read, readName, LBC_check=False):
        """
        Extracts target sequences from a single read using specified patterns.

        Parameters:
        - read (str): DNA sequence to search for patterns.
        - readName (str): Identifier for the read.
        - LBC_check (bool, optional): If True, checks for LBC presence before extraction.
        """
        if self.max_sequences_per_read == 1:
            self.analized_counter_2 += 1
            sequence = editSpacer_WFA(
                read,
                self.pattern1,
                self.pattern2,
                self.min_length,
                self.max_length,
                self.aligner_dict_1,
                self.aligner_dict_2,
            )
            if sequence == "":
                self.anal_but_no_spacer += 1
                if self.output_waste_reads:
                    self.W2.write(readName + "\n" + read + "\n")
                return
            else:
                self.anal_and_spacer += 1
                self.write_unique_sequence_to_dict(sequence, readName)
                self.write_sequence_to_fasta(sequence, readName)
                if self.return_stats:
                    self.sequenceReads += 1
                if self.UMI_present:
                    self.process_UMI_sequences([sequence], readName)

        else:
            subreads, valid_subreads = self.extract_subreads(read, LBC_check)

            if not valid_subreads:
                if self.output_waste_reads:
                    self.W1.write(readName + "\n" + read + "\n")
                return
            else:
                position = 1
                extracted_sequences = []

                for subread in subreads:
                    sequence = editSpacer_WFA(
                        subread,
                        self.pattern1,
                        self.pattern2,
                        self.min_length,
                        self.max_length,
                        self.aligner_dict_1,
                        self.aligner_dict_2,
                    )
                    if sequence:
                        self.write_sequence_to_fasta(sequence, readName, position)
                        self.write_unique_sequence_to_dict(sequence, readName)
                        extracted_sequences.append(sequence)
                        position += 1
                if self.UMI_present and len(extracted_sequences) > 0:
                    self.process_UMI_sequences(extracted_sequences, readName)

                if len(extracted_sequences) > 1:
                    self.I.write(readName + "\n" + read + "\n")
                    if self.return_stats:
                        self.multisequenceReads += 1

                if len(extracted_sequences) >= 1:
                    if self.return_stats:
                        self.sequenceReads += len(extracted_sequences)
                else:
                    if self.output_waste_reads:
                        self.W2.write(readName + "\n" + read + "\n")

        return

    def extract_subreads(self, L, LBC_check=False):
        """
        Splits a read into subreads based on pattern locations, performing alignment if necessary.

        Parameters:
        - L (str): The DNA sequence to split.
        - LBC_check (bool, optional): If True, verifies LBC presence in each subread.
        """

        subreads = []
        full_starts = []
        full_ends = []  
        patternfull_found = 0  

        # The full repeat is a literal sequence: str.find gives the same
        # non-overlapping, left-to-right matches as re.finditer, but faster.
        pos = L.find(self.patternfull) if self.patternfull else -1
        while pos != -1:
            full_starts.append(pos)
            full_ends.append(pos + len(self.patternfull))
            patternfull_found += 1
            pos = L.find(self.patternfull, pos + len(self.patternfull))

        intervals_active = True
        while (
            patternfull_found < (self.max_sequences_per_read - 1) > 0
            and intervals_active
        ):
            intervals_active = False  # Will be set to True if new patterns are found

            if not len(full_starts) == 0:
                for i in range(len(full_starts) + 1):
                    if i == 0:
                        # Search from beginning of read to first pattern
                        start_pos = 0
                        end_pos = full_starts[i] if full_starts else len(L)
                    elif i == len(full_starts):
                        # Search from last pattern to end of read
                        start_pos = full_ends[i - 1]
                        end_pos = len(L)
                    else:
                        # Search between two consecutive patterns
                        start_pos = full_ends[i - 1]
                        end_pos = full_starts[i]

                    if (end_pos - start_pos) > self.minReadLength:
                        aligner_drfull = self.patternfull_aligner_dict[
                            ((end_pos - start_pos) // 10) * 10
                        ]
                        drfull_match = aligner_drfull(
                            L[start_pos:end_pos], clip_cigar=False
                        )

                        full_start = drfull_match.text_start + start_pos
                        full_end = drfull_match.text_end + start_pos

                        if (
                            drfull_match.score > -14
                            and abs((full_end - full_start) - len(self.patternfull))
                            <= len(self.patternfull) * 0.25
                        ):
                            # Add newly found pattern to our lists
                            full_starts.append(full_start)
                            full_ends.append(full_end)
                            patternfull_found += 1
                            intervals_active = True  # Continue searching
            else:
                aligner_drfull = self.patternfull_aligner_dict[(len(L) // 10) * 10]
                drfull_match = aligner_drfull(L, clip_cigar=False)

                if (
                    drfull_match.score > -14
                    and abs(
                        (drfull_match.text_end - drfull_match.text_start)
                        - len(self.patternfull)
                    )
                    <= len(self.patternfull) * 0.25
                ):
                    full_starts.append(drfull_match.text_start)
                    full_ends.append(drfull_match.text_end)
                    patternfull_found += 1
                    intervals_active = True

        full_starts.sort()
        full_ends.sort()

        if len(full_starts) == 0:
            subreads.append(L)
            if LBC_check:
                # Verify LBC presence if required
                keep_read = self.check_LBC(L)
                if not keep_read:
                    # Update statistics and reject read
                    if self.return_stats and self.lbc is not None:
                        self.nonLBCReads += 1
                    return [], False
        else:
            # multisequenceReads counts reads with more than one extracted
            # spacer; it is incremented in extract_sequences. Counting here too
            # added every read that merely contains a full repeat.
            if LBC_check and not self.keep_multiple_without_LBC:
                keep_read = self.check_LBC(L)
                if not keep_read:
                    if self.return_stats and self.lbc is not None:
                        self.nonLBCReads += 1
                    return [], False

            for i in range(len(full_starts) + 1):
                if i == 0:
                    subread = L[: full_starts[i] + len(self.pattern2) + 8]
                    if len(subread) >= self.minReadLength:
                        subreads.append(subread)
                elif i < len(full_starts):
                    subread = L[
                        full_ends[i - 1] - (len(self.pattern1) + 8) : full_starts[i]
                        + len(self.pattern2)
                        + 8
                    ]
                    if len(subread) >= self.minReadLength:
                        subreads.append(subread)
                else:
                    subread = L[full_ends[i - 1] - (len(self.pattern1) + 8) :]
                    if len(subread) >= self.minReadLength:
                        subreads.append(subread)

        return subreads, True

    def check_LBC(self, read):
        """
        Checks for the presence of an LBC sequence and an UMI in the read, with optional alignment if not found.

        Parameters:
        - read (str): The DNA sequence to check for an LBC.
        """

        LBC_end = ""

        findLBC = read.find(self.lbc)

        if findLBC == -1:
            aligner_LBC = self.LBC_aligner_dict[(len(read) // 10) * 10]
            LBC_match = aligner_LBC(read, clip_cigar=False)

            if (
                LBC_match.text_end - LBC_match.text_start
            ) >= 6 and LBC_match.score > -14:
                self.lbc_aligned += 1
                LBC_end = LBC_match.text_end
        else:
            self.lbc_matched += 1
            LBC_match = [self.Match(findLBC, findLBC + len(self.lbc), 0)]
            LBC_end = LBC_match[0].end

        if not LBC_end:
            self.lbc_not_found += 1
            if self.umis_used:
                self.UMI_present = False
            return False
        else:
            if self.umis_used:
                self.UMI_present = True
                self.umi = read[LBC_end : LBC_end + self.umi_length]

                if len(self.umi) != self.umi_length:
                    self.NonUMIReads += 1
                    self.UMI_present = False
            else:
                self.UMI_present = False
            return True
            return True

    def write_unique_sequence_to_dict(self, sequence, readName):
        """
        Stores unique sequences in a dictionary with a count of occurrences.

        Parameters:
        - sequence (str): DNA sequence identified in the read.
        - readName (str): Identifier for the read containing the sequence.
        """
        if sequence == "":
            return

        if sequence not in self.D:
            self.D[sequence] = [readName, 0]

        self.D[sequence][1] += 1

    def write_sequence_to_fasta(self, sequence, readName, position=1):
        """
        Writes a sequence to the all-sequences FASTA file, labeled with its read name and position.

        Parameters:
        - sequence (str): DNA sequence to write.
        - readName (str): Identifier for the read containing the sequence.
        - position (int, optional): Position number if multiple sequences exist in one read.
        """
        self.K.write(f"{readName}_sequence_{position}\n{sequence}\n")

    def write_unique_sequences_to_fasta(self):
        """
        Writes unique sequences from the dictionary to the unique-sequences FASTA file,
        including optional info file with GC content.
        """
        seqlist = sorted(self.D.keys())

        for S in seqlist:
            self.G.write(f"{self.D[S][0]}_rep_{self.D[S][1]}\n{S}\n")
            if self.output_info_file:
                count = Counter(S)
                gc = (count["G"] + count["C"]) * 100 / len(S)

                self.GC.write(
                    str(S)
                    + "\t"
                    + str(len(S))
                    + "\t"
                    + str(round(gc, 2))
                    + "\t"
                    + str(self.D[S][1])
                    + "\n"
                )

    def _hamming_leq(self, a: str, b: str, t: int) -> bool:
        """Return True iff Hamming(a,b) <= t, with early exit."""
        if len(a) != len(b):
            return False

        mism = 0

        for x, y in zip(a, b):
            if x != y:
                mism += 1
                if mism > t:
                    return False

        return True

    def _umi_get(self, umi_key: str):
        """Get/create the per-UMI container."""
        return self.UMISpacers.setdefault(umi_key, {"len_buckets": {}})

    def _bucket_get(self, umi_obj, L: int):
        """Get/create the length bucket dict for this UMI and length L."""
        b = umi_obj["len_buckets"].get(L)

        if b is None:
            b = {"counts": {}}  # seq -> count
            umi_obj["len_buckets"][L] = b

        return b

    def process_UMI_sequences(
        self, extracted_sequences, readName, hamming_tol: int = 1
    ):
        """
        Groups extracted spacer sequences by their UMI and deduplicates using
        Hamming distance.
    
          (1) If the new spacer key is ≥15 chars longer than an existing entry
              under the same UMI, and Hamming(existing, rightmost_suffix) <= tol:
              canonicalise to the longer key and increment its count.
          (2) Otherwise, if an equal-length entry exists with Hamming <= tol:
              increment that entry's count.
          (3) Otherwise: register as a new unique spacer/UMI combination.
    
        UMI identity is exact string match. All UMIs reaching this function are
        guaranteed to be exactly self.umi_length bases (enforced by check_LBC).
        """
        num_sequences = len(extracted_sequences)
        new_key = (
            "_".join(extracted_sequences)
            if num_sequences > 1
            else extracted_sequences[0]
        )
        readName = f"{readName}_{num_sequences}"
        new_len = len(new_key)

        umi_key = self.umi
        umi_obj = self._umi_get(umi_key)

        max_ex_len = new_len - 15
        if max_ex_len > 0:
            for ex_len, bucket in umi_obj["len_buckets"].items():
                if ex_len == 0 or ex_len > max_ex_len:
                    continue
                right_sub = new_key[
                    -ex_len:
                ]
                counts = bucket["counts"]
                for existing_key, cnt in counts.items():
                    if self._hamming_leq(existing_key, right_sub, hamming_tol):
                        if existing_key in self.UniqueSpacersUMI:
                            if umi_key in self.UniqueSpacersUMI[existing_key]:
                                del self.UniqueSpacersUMI[existing_key][umi_key]
                                if not self.UniqueSpacersUMI[existing_key]:
                                    del self.UniqueSpacersUMI[existing_key]

                        if new_key not in self.UniqueSpacersUMI:
                            self.UniqueSpacersUMI[new_key] = {umi_key: readName}
                        else:
                            if umi_key not in self.UniqueSpacersUMI[new_key]:
                                self.UniqueSpacersUMI[new_key][umi_key] = readName

                        new_bucket = self._bucket_get(umi_obj, new_len)
                        old_cnt = cnt
                        del counts[existing_key]
                        new_counts = new_bucket["counts"]
                        new_counts[new_key] = new_counts.get(new_key, 0) + old_cnt + 1
                        return

        bucket = self._bucket_get(umi_obj, new_len)
        counts = bucket["counts"]

        if new_key in counts:
            counts[new_key] += 1
            return

        for existing_key in counts.keys():
            if self._hamming_leq(existing_key, new_key, hamming_tol):
                counts[existing_key] += 1
                return

        counts[new_key] = 1

        if new_key in self.UniqueSpacersUMI:
            if umi_key not in self.UniqueSpacersUMI[new_key]:
                self.UniqueSpacersUMI[new_key][umi_key] = readName
        else:
            self.UniqueSpacersUMI[new_key] = {umi_key: readName}

    def initialize_outputs(self, outPath, outName):
        """
        Initializes output files and counters based on user settings.

        Parameters:
        - outPath (str): Directory for output files.
        - outName (str): Base name for output files.
        """

        if self.output_info_file:
            self.GC = open(outPath + outName + ".info.txt", mode="w")
            self.GC.write(
                "Unique_Spacer_Sequence"
                + "\t"
                + "Sequence_Length"
                + "\t"
                + "GC_content"
                + "\t"
                + "count"
                + "\n"
            )

        if self.umis_used:
            self.U = open(outPath + outName + ".umi.fasta", mode="w")

            if self.return_stats:
                self.US = open(outPath + "umiStats.txt", mode="a")

            self.UMISpacers = {}
            self.UniqueSpacersUMI = {}  # {spacer_seq: {umi_key: readname}}

            self.UniqueAcquisitionsUMI = 0
            self.UniqueUMIs = 0
            self.NonUMIReads = 0
            self.UniqueSingleSequenceUMI = 0
            self.UniqueMultiSequenceUMI = 0

            if self.output_info_file:
                self.UGC = open(outPath + outName + ".umi.info.txt", mode="w")
                self.UGC.write(
                    "Unique_Spacer_Sequence"
                    + "\t"
                    + "UMI"
                    + "\t"
                    + "Sequence_Length"
                    + "\t"
                    + "GC_content"
                    + "\t"
                    + "count"
                    + "\n"
                )

        if self.return_stats:
            self.SS = open(outPath + "summaryStats.txt", mode="a")

            self.rawReads = 0
            self.sequenceReads = 0
            self.multisequenceReads = 0

        self.nonLBCReads = 0
        self.D = {}

        self.K = open(outPath + outName + ".all.fasta", mode="w")
        print("all fasta path: ", outPath + outName + ".all.fasta")
        self.G = open(outPath + outName + ".unique.fasta", mode="w")

        if self.max_sequences_per_read > 1 and self.patternfull is not None:
            self.I = open(outPath + outName + ".multiple.fasta", mode="w")

        if self.output_waste_reads:
            self.W1 = open(outPath + outName + ".nonLBC.fasta", mode="w")
            self.W2 = open(outPath + outName + ".LBC_noSpacers.fasta", mode="w")

    def write_UMIs_to_fasta_and_txt(self, outName):
        """
        Writes UMI and sequence information to UMI-specific FASTA and summary text files.

        Parameters:
        - outName (str): Base name for output files.
        """
        for sq in self.UniqueSpacersUMI:
            for readname in self.UniqueSpacersUMI[sq].values():
                self.UniqueAcquisitionsUMI += 1
                if readname.endswith("_1"):  # process_UMI_sequences appends _<n spacers>
                    self.UniqueSingleSequenceUMI += 1
                else:
                    self.UniqueMultiSequenceUMI += 1

                if "_" not in sq and len(sq) > 0:
                    self.U.write(f"{readname}\n{sq}\n")
                else:
                    for index, spcr in enumerate(sq.split("_")):
                        if len(spcr) > 0:
                            self.U.write(f"{readname}_spacerPosition_{index}\n{spcr}\n")

        if self.output_info_file:
            # UMISpacers: {umi: {"len_buckets": {length: {"counts": {key: count}}}}};
            # key is one spacer, or the spacers of a read joined with "_"
            for umi, umi_obj in self.UMISpacers.items():
                for bucket in umi_obj["len_buckets"].values():
                    for spcr, count in bucket["counts"].items():
                        bases = spcr.replace("_", "")
                        gc_content = (
                            (bases.count("G") + bases.count("C")) * 100 / len(bases)
                        )
                        self.UGC.write(
                            f"{spcr}\t{umi}\t{len(bases)}\t{round(gc_content, 2)}\t{count}\n"
                        )

        if self.return_stats and self.umis_used:
            self.US.write(
                f"{outName}\t{self.rawReads}\t{self.nonLBCReads}\t{self.UniqueUMIs}\t{self.NonUMIReads}\t"
                f"{self.UniqueAcquisitionsUMI}\t{self.UniqueSingleSequenceUMI}\t{self.UniqueMultiSequenceUMI}\n"
            )
            self.US.close()
        self.U.close()
        if self.output_info_file:
            self.UGC.close()


def plasmid_name_variants(plasmid):
    """
    The plasmid name as configured and its variant with/without the
    underscore between letters and digits ("pFS_0453" <-> "pFS0453").
    """
    if "_" in plasmid:
        alt = plasmid.split("_")[0] + plasmid.split("_")[1]
    else:
        alt = "_".join(re.findall(r"\d+|\D+", plasmid))
    return [plasmid, alt]


def find_plasmid_reference(plasmids, sample, genomepath):
    """
    Returns the plasmid reference folder name for a sample, or None.

    The plasmid is the configured one whose name (or underscore variant)
    occurs in the sample name; if several do, the longest name wins, so
    pFS_045 cannot capture pFS_0453 samples. Without a match the first
    configured plasmid is used. The reference folder must be named exactly
    like the plasmid (or its variant), as prepare_bowtie_indices expects;
    prefix matches such as pFS_04531 for pFS_0453 are not accepted.
    """
    plasmidlist = [plasmid.strip() for plasmid in plasmids.split(",") if plasmid.strip()]
    if not plasmidlist:
        return None

    pl = plasmidlist[0]
    best = -1
    for p in plasmidlist:
        for name in plasmid_name_variants(p):
            if name in sample and len(name) > best:
                pl, best = p, len(name)

    for name in plasmid_name_variants(pl):
        if os.path.isdir(os.path.join(genomepath, name)):
            return name

    print(
        f"Plasmid reference not found for sample {sample}; proceeding with genome only"
    )
    return None


def identify_lbc(DR1, DRFULL, input_file, output_file):
    """
    Identifies the library barcode (LBC) from the input file and writes the LBC and its count to the output file.
    """
    DR2full = DRFULL.split(DR1)[0]
    LBCdict = defaultdict(int)

    with open(input_file, "r") as fasta_file:
        for read in fasta_file:
            if read[0] == ">":
                pass
            else:
                if DR2full in read:
                    index = read.index(DR2full)
                    lbc = read[index + len(DR2full) : index + len(DR2full) + 20]
                    lbc = lbc.strip()
                    LBCdict[lbc] += 1
    if LBCdict:
        with open(output_file, "w") as f:
            tsv_writer = csv.writer(f, delimiter="\t")
            for char, count in sorted(
                LBCdict.items(), key=lambda item: item[1], reverse=True
            ):
                tsv_writer.writerow([char, count])

        LBC = sorted(LBCdict.items(), key=lambda item: item[1], reverse=True)[0][0]
        return LBC
    else:
        print("No LBC found in the input file")
        return None


def editSpacer_WFA(
    read,
    firstRepeat,
    secondRepeat,
    minSpacer,
    maxSpacer,
    dr1_aligner_dict,
    dr2_aligner_dict,
):
    """
    Uses the WFA2 aligner to find the first and second repeat in the read and extract the spacer sequence between them.
    """
    findDR1 = read.find(firstRepeat)
    firstMatch = ""
    spacerStart = ""

    if findDR1 == -1:
        dr1_aligner = dr1_aligner_dict[(len(read) // 10) * 10]
        firstMatch = dr1_aligner(read, clip_cigar=False)

        if (firstMatch.text_end - firstMatch.text_start) >= 6 and firstMatch.score > -8:
            spacerStart = firstMatch.text_end

    elif findDR1 != -1:
        firstMatch = [Match(findDR1, findDR1 + len(firstRepeat), 0)]
        spacerStart = firstMatch[0].end

    if not spacerStart:
        return ""  

    findDR2 = read.find(secondRepeat)
    secondMatch = ""
    spacerEnd = ""

    if findDR2 == -1:
        dr2_aligner = dr2_aligner_dict[(len(read) // 10) * 10]
        secondMatch = dr2_aligner(read, clip_cigar=False)

        if (
            secondMatch.text_end - secondMatch.text_start
        ) >= 6 and secondMatch.score > -8:
            spacerEnd = secondMatch.text_start

    elif findDR2 != -1:
        secondMatch = [Match(findDR2, findDR2 + len(secondRepeat), 0)]
        spacerEnd = secondMatch[0].start

    if not spacerEnd:
        return ""

    spacer = read[spacerStart:spacerEnd]

    if len(spacer) > maxSpacer:
        return ""
    if len(spacer) < minSpacer:
        return ""

    return spacer


def construct_aligners(pattern, min_text_length, max_text_length):
    """
    Constructs WFA2 aligner objects based on a minimal and maximal length of the read where a spacer is searched.
    """

    # Imported here, not at the top of the module: only the spacer extractor
    # aligns, so the Snakefile and the alignment/counting scripts that use
    # other helpers from this module do not need pywfa installed.
    from pywfa import WavefrontAligner

    aligner_dict = {}
    # Reads are looked up by (length // 10) * 10, so the bins must start at a
    # multiple of 10; starting at min_text_length gave a KeyError for any
    # min_read_length that is not one.
    for length in range((min_text_length // 10) * 10, max_text_length + 1, 10):
        aligner = WavefrontAligner(
            pattern,
            gap_opening=4,
            gap_opening2=24,
            gap_extension=2,
            text_end_free=length,
            text_begin_free=length,
        )
        aligner_dict[length] = aligner

    return aligner_dict


def prepare_genome_directory(genome_folder, plasmid_folders, output_folder):
    """
    Builds subdirectories for genome and plasmid FASTA files and creates Bowtie2 indices for each.
    """

    genome_name = os.path.basename(genome_folder)

    genome_fasta = os.path.join(genome_folder, f"{genome_name}.fasta")
    genome_index_output = os.path.join(genome_folder, genome_name)

    if not bowtie2_index_exists(genome_folder, genome_name):
        print(f"Creating Bowtie2 index for genome: {genome_name}")
        create_bowtie_index(genome_fasta, genome_index_output)
    else:
        print(f"Bowtie2 index for genome {genome_name} already exists.")

    for plasmid_folder in plasmid_folders:
        plasmid_name = os.path.basename(plasmid_folder)

        plasmid_fasta = os.path.join(plasmid_folder, f"{plasmid_name}.fasta")
        plasmid_index_output = os.path.join(plasmid_folder, plasmid_name)

        if not bowtie2_index_exists(plasmid_folder, plasmid_name):
            print(f"Creating Bowtie2 index for plasmid: {plasmid_name}")
            create_bowtie_index(plasmid_fasta, plasmid_index_output)
        else:
            print(f"Bowtie2 index for plasmid {plasmid_name} already exists.")

        combined_name = f"{genome_name}.{plasmid_name}"
        combined_folder = os.path.join(output_folder, combined_name)
        combined_fasta = os.path.join(combined_folder, f"{combined_name}.fasta")

        if not os.path.exists(combined_folder):
            os.makedirs(combined_folder)

        if not os.path.exists(combined_fasta):
            print(f"Creating combined FASTA for {genome_name} and {plasmid_name}")
            with open(combined_fasta, "w") as outfile:
                with open(genome_fasta, "r") as infile:
                    outfile.write(infile.read())
                with open(plasmid_fasta, "r") as infile:
                    outfile.write(infile.read())
        else:
            print(f"Combined FASTA {combined_fasta} already exists.")

        if not bowtie2_index_exists(combined_folder, combined_name):
            print(
                f"Creating Bowtie2 index for combined genome-plasmid: {combined_name}"
            )
            create_bowtie_index(
                combined_fasta, os.path.join(combined_folder, combined_name)
            )
        else:
            print(
                f"Bowtie2 index for combined genome-plasmid {combined_name} already exists."
            )


def bowtie2_index_exists(directory, fasta_name):
    """
    Checks if Bowtie2 index files exist for a given FASTA file.
    """

    index_files = [f"{fasta_name}.{i}.bt2" for i in range(1, 5)]
    print("index_files", index_files)
    print("file path", os.path.join(directory, index_files[0]))
    return all(
        os.path.exists(os.path.join(directory, index_file))
        for index_file in index_files
    )


def create_bowtie_index(fasta_file, index_output):
    """
    Runs bowtie2-build command to create indices.
    """

    command = ["bowtie2-build", fasta_file, index_output]
    subprocess.run(command, check=True)  # a failed build must stop the run
    print(f"Bowtie2 index created for {fasta_file}")


def check_file_exists(file_path, file_type):
    if not os.path.exists(file_path):
        print(f"Error: {file_type} file missing: {file_path}")
        return False
    return True


def SE_reads_rmdup(inFile, outFile):
    """
    Removes duplicate alignments from a SAM file, keeping the first record for
    each (reference, strand, start coordinate, sequence length).

    Reference and strand are part of the key because the same start coordinate
    on another contig (e.g. genome vs plasmid) or on the other strand is a
    different spacer. Header lines are the lines that start with "@"; a read
    name may contain "@" too.
    """
    if ".sam" not in inFile:
        raise ValueError(f"SE_reads_rmdup expects a SAM file, got: {inFile}")

    with open(inFile, mode="r") as F, open(outFile, mode="w") as G:
        seen = set()

        for L in F:
            if L.startswith("@"):
                G.write(L)
                continue
            fields = L.split("\t")
            reference = fields[2]
            strand = int(fields[1]) & 16  # 16 = read aligned to the reverse strand
            start_coord = fields[3]
            seq_length = len(fields[9])

            key = (reference, strand, start_coord, seq_length)
            if key in seen:
                continue
            seen.add(key)
            G.write(L)


def on_off(value, key="value"):
    """
    Normalises an on/off config switch to "on" or "off". Accepts the strings
    on/off/true/false/yes/no/1/0 and booleans, which is what YAML makes of
    unquoted on/off/true/false. Anything else raises instead of silently
    behaving like one of the two.
    """
    if isinstance(value, bool):
        return "on" if value else "off"
    v = str(value).strip().lower()
    if v in ("on", "true", "yes", "1"):
        return "on"
    if v in ("off", "false", "no", "0"):
        return "off"
    raise ValueError(f'config: {key} must be "on" or "off", got {value!r}')


def lane_regex(pattern_str):
    """
    Turns a lane pattern such as "_LX" into a regex; "X" or "x" stands for the
    lane number ("_L001" and "_L1" both match "_LX").
    """
    return re.compile(
        "".join(r"\d+" if c in "Xx" else re.escape(c) for c in pattern_str)
    )


def find_lane_groups(DATAPATH, pattern_str):
    """
    Finds the per-lane FASTQ files in DATAPATH that belong to the same sample.

    Returns {sample: [lane files, sorted]} for every sample with two or more
    lane files. The sample name is the file name up to the last lane token,
    e.g. "Name_S1_L001_R1_001.fastq.gz" and "Name_S1_L002_R1_001.fastq.gz"
    become sample "Name_S1". Files are grouped by the exact name before and
    after the lane token, so "S1_L001" and "S10_L001" stay apart and R1 and R2
    files are never put together.

    Nothing is written or deleted; the Snakefile merges each group in the
    merge_lanes rule.
    """
    regex = lane_regex(pattern_str)
    groups = defaultdict(list)  # (prefix, suffix) -> files

    for f in sorted(os.listdir(DATAPATH)):
        if not f.endswith(".fastq.gz"):
            continue
        matches = list(regex.finditer(f[: -len(".fastq.gz")]))
        if not matches:
            continue
        m = matches[-1]
        groups[(f[: m.start()], f[m.end() :])].append(os.path.join(DATAPATH, f))

    lane_groups = {}
    for (prefix, suffix), files in groups.items():
        if len(files) < 2:
            continue  # a single lane file is used as it is, under its own name
        if prefix in lane_groups:
            raise ValueError(
                f"Lane files of sample '{prefix}' differ after the lane token "
                f"(e.g. '{suffix}'); this happens when R1 and R2 files are both "
                f"in datafolder. The pipeline uses single-end reads: move the "
                f"other files out of {DATAPATH} or set mergelanes to \"off\"."
            )
        if os.path.exists(os.path.join(DATAPATH, prefix + ".fastq.gz")):
            raise ValueError(
                f"{DATAPATH} contains both {prefix}.fastq.gz and per-lane files "
                f"for it ({os.path.basename(files[0])}, ...). Remove one of them."
            )
        lane_groups[prefix] = files

    return lane_groups


def create_paths(EXPERIMENT, UMI):
    """
    Creates necessary output directories and initializes header files for statistics.
    """ 
    mkdirectories = str(
        "mkdir -p "
        + EXPERIMENT
        + "/slurm "
        + EXPERIMENT
        + "/intermediates "
        + EXPERIMENT
        + "/intermediates/fastas "
        + EXPERIMENT
        + "/intermediates/fastqc "
        + EXPERIMENT
        + "/intermediates/trimmedFastqs "
        + EXPERIMENT
        + "/outputs/spacers "
        + EXPERIMENT
        + "/outputs/alignments "
        + EXPERIMENT
        + "/outputs/countsMatrices "
        + EXPERIMENT
        + "/outputs/alignments/mergedSams "
        + EXPERIMENT
        + "/outputs/alignments/mergedBams "
        + EXPERIMENT
        + "/outputs/alignments/plasmidBams "
        + EXPERIMENT
        + "/outputs/alignments/plasmidFastas "
        + EXPERIMENT
        + "/outputs/alignments/genomeBams "
        + EXPERIMENT
        + "/outputs/alignments/genomeFastas"
    )

    os.system(mkdirectories)

    summaryStatsheader = str(
        'echo "sampleName\ttotalReads\tnonLBCReads\tidentifiedSpacers\t'
        'uniqueSpacers\tmultiSequenceReads" > '
        + f"{EXPERIMENT}/outputs/spacers/summaryStats.txt"
    )

    uniqueCountStatsheader = str(
        "echo"
        + " "
        + '"'
        + "sampleName"
        + "\t"
        + "genomeCounts"
        + "\t"
        + "plasmidCounts"
        + '"'
        + ">"
        + EXPERIMENT
        + "/outputs/countsMatrices/totalCounts.txt"
    )
    if not os.path.isfile(EXPERIMENT + "/outputs/spacers/summaryStats.txt"):
        os.system(summaryStatsheader)
    if not os.path.isfile(EXPERIMENT + "/outputs/countsMatrices/totalCounts.txt"):
        os.system(uniqueCountStatsheader)

    # repeat directory creation and adding headers for umi analysis

    if "on" in UMI:
        umiDir = str(
            "mkdir -p "
            + EXPERIMENT
            + "/outputs_umi/spacers "
            + EXPERIMENT
            + "/outputs_umi/alignments "
            + EXPERIMENT
            + "/outputs_umi/countsMatrices "
            + EXPERIMENT
            + "/outputs_umi/alignments/mergedSams "
            + EXPERIMENT
            + "/outputs_umi/alignments/mergedBams "
            + EXPERIMENT
            + "/outputs_umi/alignments/plasmidBams "
            + EXPERIMENT
            + "/outputs_umi/alignments/plasmidFastas "
            + EXPERIMENT
            + "/outputs_umi/alignments/genomeBams "
            + EXPERIMENT
            + "/outputs_umi/alignments/genomeFastas"
        )
        os.system(umiDir)
        umiStatsheader = str(
            "echo"
            + " "
            + '"'
            + "sampleName"
            + "\t"
            + "totalReads"
            + "\t"
            + "nonLBCReads"
            + "\t"
            + "UniqueUMIs"
            + "\t"
            + "NonUMIReads"
            + "\t"
            + "uniqueSpacers"
            + "\t"
            + "uniqueSingleAcquisitions"
            + "\t"
            + "uniqueDoubleAcquisitions"
            + '"'
            + ">"
            + EXPERIMENT
            + "/outputs/spacers/umiStats.txt"
        )
        umiCountStatsheader = str(
            "echo"
            + " "
            + '"'
            + "sampleName"
            + "\t"
            + "genomeCounts"
            + "\t"
            + "plasmidCounts"
            + '"'
            + ">"
            + EXPERIMENT
            + "/outputs_umi/countsMatrices/totalCounts.txt"
        )
        # the extractor appends one line per sample to outputs/spacers/umiStats.txt
        if not os.path.isfile(EXPERIMENT + "/outputs/spacers/umiStats.txt"):
            os.system(umiStatsheader)

        if not os.path.isfile(
            str(EXPERIMENT + "/outputs_umi/countsMatrices/totalCounts.txt")
        ):
            os.system(umiCountStatsheader)

def execute_command(command):
    """
    Executes a shell command and checks for errors.
    """    
    subprocess.run(command, shell=True, check=True)


def execute_command_argv(args):
    """
    Executes a command given as an argv list (no shell), and checks for errors.

    Use this instead of execute_command() whenever the command includes a long,
    variable-length list of arguments (e.g. hundreds/thousands of BAM paths for
    featureCounts) — execute_command()'s shell=True wraps the whole command as
    ONE string passed to `/bin/sh -c`, and that single argument is capped at
    MAX_ARG_STRLEN (128 KiB on Linux) regardless of the much larger aggregate
    ARG_MAX. Passing argv as a real list keeps each path its own argv entry,
    avoiding that per-argument cap. (This bit a 938-sample run: the joined BAM
    list alone was 127,351 bytes, just under the 131,072-byte limit; plasmid
    BAM lists were larger still and failed outright with "Argument list too
    long".)
    """
    subprocess.run(args, check=True)


def bam_to_fasta(bam, fasta):
    """
    Writes the primary alignments in `bam` to `fasta`, one record per
    alignment, in read orientation (reverse-strand alignments are
    reverse-complemented, as samtools fasta does), and returns their number.

    samtools fasta is not used because it treats consecutive records with the
    same name as one read. Spacers from the same sequencing read share that
    read's name, and after sorting two of them can be neighbours, so samtools
    fasta dropped one, and the genome/plasmid counts in totalCounts.txt,
    counted from its output, were too low.
    """
    complement = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    n = 0
    with subprocess.Popen(
        ["samtools", "view", "-F", "0x900", bam], stdout=subprocess.PIPE, text=True
    ) as proc, open(fasta, "w") as out:
        for line in proc.stdout:
            fields = line.split("\t", 10)
            seq = fields[9]
            if int(fields[1]) & 16:
                seq = seq.translate(complement)[::-1]
            out.write(f">{fields[0]}\n{seq}\n")
            n += 1
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, ["samtools", "view", bam])
    return n


def sanitize_filename_part(name):
    """
    Replaces characters that are unsafe inside a filename with underscores.
    """
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def split_bam_by_reference(merged_bam, references, out_bam, part_prefix):
    """
    Extracts each reference sequence of merged_bam into its own BAM, merges
    those into out_bam, and deletes the per-reference parts.

    Reference names come from the FASTA headers, so they can contain anything
    the person who built the reference typed, parentheses included (e.g.
    'pXYZ_(map)'), and passing those through execute_command()'s shell=True
    made /bin/sh abort with
    'Syntax error: "(" unexpected'. check=True then killed the whole alignment
    script, so every affected sample lost its plasmid BAM, its genome BAM index
    and its totalCounts row - and because featurecounts.py inner-joins
    totalCounts into summaryStats, those samples vanished from the results with
    no error anywhere near the output. Hence argv everywhere here (no shell),
    and sanitized names for the part files.

    Building the part list explicitly rather than globbing '{sample}.*.bam' also
    means a leftover part from an earlier crashed run cannot be merged into this
    run's output.
    """
    parts = []
    for reference in references:
        part = f"{part_prefix}.{sanitize_filename_part(reference)}.bam"
        execute_command_argv(
            ["samtools", "view", "-b", "-o", part, merged_bam, reference]
        )
        parts.append(part)
    execute_command_argv(["samtools", "merge", "-f", "-o", out_bam] + parts)
    for part in parts:
        os.remove(part)


GFF_ID_FALLBACKS = ("Name", "gene", "locus_tag", "ID")


def gff_with_feature_ids(gff, feature, feature_id, out_dir):
    """
    featureCounts silently skips every `feature` line that lacks the attribute
    it groups by (-g `feature_id`), e.g. GFFs exported from Geneious with Name=
    but no gene=. Returns `gff` itself if no line lacks it; otherwise a copy in
    `out_dir` in which it is taken from Name, gene, locus_tag or ID (the first
    one present). The reference file is never changed.
    """
    lines, filled, unnamed = [], 0, 0
    with open(gff) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) == 9 and cols[2] == feature:
                attrs = dict(a.strip().split("=", 1) for a in cols[8].split(";") if "=" in a)
                if not attrs.get(feature_id):
                    value = next((attrs[k] for k in GFF_ID_FALLBACKS if k != feature_id and attrs.get(k)), None)
                    if value is None:
                        unnamed += 1
                    else:
                        cols[8] = cols[8].rstrip(";") + f";{feature_id}={value}"
                        line, filled = "\t".join(cols) + "\n", filled + 1
            lines.append(line)
    if unnamed:
        print(f"Warning: {unnamed} {feature} features in {gff} have none of the attributes "
              f"{feature_id}, {', '.join(GFF_ID_FALLBACKS)}; featureCounts skips them.")
    if not filled:
        return gff
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, os.path.basename(gff))
    with open(out, "w") as f:
        f.writelines(lines)
    print(f"{gff}: {filled} {feature} features had no {feature_id} attribute; counted with "
          f"the first of {', '.join(GFF_ID_FALLBACKS)} they have (copy: {out}).")
    return out
