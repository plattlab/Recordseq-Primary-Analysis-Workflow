"""spacer_count_table.py: n_reads per spacer (rank 1 only), n_umis from the UMI FASTA."""
import gzip
import subprocess
import sys

A = "ACGTTGCAAGGCTTACCGATCGATGGCATTACGA"
B = "TTGACCGTAGCATCGGATACCGTTAGCAATGCCA"
C = "GGCATTCCAGTTAGCCTAGGACTTACGATGCAAT"


def run(tmp_path, scripts, all_fasta, umi_fasta=None):
    (tmp_path / "s.all.fasta").write_text(all_fasta)
    cmd = [sys.executable, str(scripts / "spacer_count_table.py"), "--all-fasta", str(tmp_path / "s.all.fasta"),
           "--sample", "s", "--out-tsv", str(tmp_path / "out.tsv.gz")]
    if umi_fasta is not None:
        (tmp_path / "s.umi.fasta").write_text(umi_fasta)
        cmd += ["--umi-fasta", str(tmp_path / "s.umi.fasta")]
    subprocess.run(cmd, check=True)
    with gzip.open(tmp_path / "out.tsv.gz", "rt") as f:
        lines = f.read().splitlines()
    return lines[0], {c[0]: (c[2], c[3]) for c in (line.split("\t") for line in lines[1:])}


def test_each_read_counted_once(tmp_path, scripts):
    all_fasta = (f">r1 1 length=151_sequence_1\n{A}\n>r2 2 length=151_sequence_1\n{A}\n"
                 f">r3 3 length=151_sequence_1\n{B}\n")
    header, rows = run(tmp_path, scripts, all_fasta)
    assert header == "spacer\tsample\tn_reads\tn_umis"
    assert rows == {A: ("2", "NA"), B: ("1", "NA")}


def test_only_the_first_spacer_of_a_read_is_counted(tmp_path, scripts):
    all_fasta = f">r1 1_sequence_1\n{A}\n>r1 1_sequence_2\n{C}\n"
    _, rows = run(tmp_path, scripts, all_fasta)
    assert rows == {A: ("1", "NA")}


def test_umi_counts(tmp_path, scripts):
    all_fasta = f">r1_sequence_1\n{A}\n>r2_sequence_1\n{A}\n>r3_sequence_1\n{A}\n"
    umi_fasta = f">r1_1\n{A}\n>r3_1\n{A}\n"  # two molecules (r2 was a PCR duplicate of r1)
    _, rows = run(tmp_path, scripts, all_fasta, umi_fasta)
    assert rows == {A: ("3", "2")}


def test_empty_input_gives_header_only(tmp_path, scripts):
    header, rows = run(tmp_path, scripts, "")
    assert header == "spacer\tsample\tn_reads\tn_umis" and rows == {}
