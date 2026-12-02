"""SE_reads_rmdup: one alignment per (contig, strand, start, length)."""
from utilities import SE_reads_rmdup

HEADER = "@HD\tVN:1.6\n@SQ\tSN:U00096.3\tLN:50000\n@SQ\tSN:pFS_0453\tLN:6350\n"
SEQ = "ACGTTGCAAGGCTTACCGATCGATGGCATTACGA"


def rec(name, flag, ref, pos, seq=SEQ):
    return f"{name}\t{flag}\t{ref}\t{pos}\t42\t{len(seq)}M\t*\t0\t0\t{seq}\t*\n"


def dedup(tmp_path, *records):
    sam, out = tmp_path / "in.sam", tmp_path / "out.sam"
    sam.write_text(HEADER + "".join(records))
    SE_reads_rmdup(str(sam), str(out))
    lines = out.read_text().splitlines()
    headers = [line for line in lines if line.startswith("@")]
    names = [line.split("\t")[0] for line in lines if not line.startswith("@")]
    return headers, names


def test_header_is_kept(tmp_path):
    headers, _ = dedup(tmp_path, rec("a", 0, "U00096.3", 1625))
    assert headers == HEADER.splitlines()


def test_genome_and_plasmid_spacer_with_same_start_are_both_kept(tmp_path):
    _, names = dedup(tmp_path, rec("genome", 0, "U00096.3", 1625), rec("plasmid", 0, "pFS_0453", 1625))
    assert names == ["genome", "plasmid"]


def test_both_strands_are_kept(tmp_path):
    _, names = dedup(tmp_path, rec("plus", 0, "U00096.3", 1625), rec("minus", 16, "U00096.3", 1625))
    assert names == ["plus", "minus"]


def test_same_contig_strand_start_and_length_collapse(tmp_path):
    variant = SEQ[:10] + "T" + SEQ[11:]
    _, names = dedup(tmp_path, rec("a", 0, "U00096.3", 1625), rec("b", 0, "U00096.3", 1625, variant))
    assert names == ["a"]


def test_other_length_at_same_start_is_kept(tmp_path):
    _, names = dedup(tmp_path, rec("a", 0, "U00096.3", 1625), rec("b", 0, "U00096.3", 1625, SEQ + "A"))
    assert names == ["a", "b"]


def test_at_sign_in_read_name_is_not_a_header(tmp_path):
    _, names = dedup(tmp_path, rec("a", 0, "U00096.3", 1625), rec("b@x", 0, "U00096.3", 1625))
    assert names == ["a"]


def test_bam_to_fasta_keeps_neighbouring_records_with_the_same_name(tmp_path):
    """Two spacers of one read share its name; both must be written and counted."""
    import shutil
    import subprocess

    import pytest

    from utilities import bam_to_fasta

    if shutil.which("samtools") is None:
        pytest.skip("needs samtools")
    sam = tmp_path / "x.sam"
    other = "TTGACCGTAGCATCGGATACCGTTAGCAATGCCA"
    sam.write_text(HEADER + rec("r1", 0, "U00096.3", 1625) + rec("r1", 16, "U00096.3", 1700, other))
    subprocess.run(["samtools", "view", "-b", "-o", str(tmp_path / "x.bam"), str(sam)], check=True)
    n = bam_to_fasta(str(tmp_path / "x.bam"), str(tmp_path / "x.fasta"))
    revcomp = other.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert n == 2
    assert (tmp_path / "x.fasta").read_text() == f">r1\n{SEQ}\n>r1\n{revcomp}\n"
