"""spacerExtractor.py / PatternBoundExtractor on synthetic reads (needs pywfa)."""
import re
import subprocess
import sys

import pytest

pytest.importorskip("pywfa")

from reads import A, B, C, LBC, double, fasta, junk, single  # noqa: E402
from utilities import construct_aligners  # noqa: E402


def extract(tmp_path, scripts, reads, *options):
    (tmp_path / "s.fasta").write_text(fasta(reads))
    cmd = [sys.executable, str(scripts / "spacerExtractor.py"), "--inFile", str(tmp_path / "s.fasta"),
           "--outPath", str(tmp_path), "--outName", "s",
           "--drOne", "GAATTGAAAC", "--drTwo", "GTCGTACTTT", "--drFull", "GTCGTACTTTACCTAAAAGGAATTGAAAC",
           "--LBC", LBC, "--UMIlength", "10", "--minLength", "20", "--maxLength", "180",
           "--multiSpacerRequireLBC", "off", "--maxExpectedSpacersPerRead", "2", *options]
    subprocess.run(cmd, check=True, capture_output=True)
    return tmp_path


def entries(path):
    lines = path.read_text().splitlines()
    return list(zip(lines[0::2], lines[1::2]))


def test_single_spacer(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A), single(A, umi="TTTTGGGGCC"), single(B)])
    assert [s for _, s in entries(out / "s.all.fasta")] == [A, A, B]
    unique = {s: int(re.search(r"_rep_(\d+)$", h).group(1)) for h, s in entries(out / "s.unique.fasta")}
    assert unique == {A: 2, B: 1}


def test_mismatch_in_dr2_goes_through_wfa(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A, dr2="GTCGAACTTT")])
    assert [s for _, s in entries(out / "s.all.fasta")] == [A]


def test_two_spacers_in_one_read(tmp_path, scripts):
    out = extract(tmp_path, scripts, [double(A, B), single(C)])
    got = [(h.rsplit("_sequence_", 1)[1], s) for h, s in entries(out / "s.all.fasta")]
    assert got == [("1", A), ("2", B), ("1", C)]
    # summaryStats: name, reads, nonLBC, spacers, unique spacers, reads with >1 spacer
    assert (out / "summaryStats.txt").read_text().split() == ["s", "2", "0", "3", "3", "1"]


def test_read_without_lbc_is_counted_and_written_when_debug_is_on(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A), junk()], "--wastedReads", "on")
    assert (out / "summaryStats.txt").read_text().split()[2] == "1"
    assert [s for _, s in entries(out / "s.nonLBC.fasta")] == [junk()]


def test_info_file_is_written_when_requested(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A), single(A), single(B)], "--infoFile", "on")
    rows = [line.split("\t") for line in (out / "s.info.txt").read_text().splitlines()[1:]]
    assert sorted((r[0], r[1], r[3]) for r in rows) == sorted([(A, str(len(A)), "2"), (B, str(len(B)), "1")])


def test_info_file_is_not_written_by_default(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A)])
    assert not (out / "s.info.txt").exists()


def test_umi_mode_with_info_file(tmp_path, scripts):
    reads = [single(A, umi="AAAAACCCCC"), single(A, umi="AAAAACCCCC"), single(A, umi="GGGGGTTTTT")]
    out = extract(tmp_path, scripts, reads, "--UMI", "on", "--infoFile", "on")
    assert [s for _, s in entries(out / "s.umi.fasta")] == [A, A]  # two molecules
    rows = sorted(line.split("\t")[1:] for line in (out / "s.umi.info.txt").read_text().splitlines()[1:])
    assert rows == [["AAAAACCCCC", str(len(A)), rows[0][2], "2"], ["GGGGGTTTTT", str(len(A)), rows[1][2], "1"]]


def test_aligner_bins_start_at_a_multiple_of_ten():
    assert min(construct_aligners("GAATTGAAAC", 25, 180)) == 20


def test_min_read_length_not_a_multiple_of_ten(tmp_path, scripts):
    out = extract(tmp_path, scripts, [single(A, dr2="GTCGAACTTT")], "--minLength", "25")
    assert [s for _, s in entries(out / "s.all.fasta")] == [A]
