"""The runner scripts must fail when their tool fails, even if outputs exist."""
import gzip
import shutil
import subprocess

import pytest

FAKE_EXTRACTOR = {
    # writes its outputs, then dies the way an out-of-memory kill would
    "killed": "import os, signal, sys\n"
              "o = sys.argv[sys.argv.index('--outPath') + 1] + '/s'\n"
              "open(o + '.all.fasta', 'w').write('>r_sequence_1\\nACGT\\n')\n"
              "open(o + '.unique.fasta', 'w').write('')\n"
              "os.kill(os.getpid(), signal.SIGKILL)\n",
    "no_lbc": "import sys\nprint('No LBC found in the input file')\n"
              "sys.exit('No LBC found in reads. Please provide LBC sequence or check input file.')\n",
    "ok": "import sys\n"
          "o = sys.argv[sys.argv.index('--outPath') + 1] + '/s'\n"
          "open(o + '.all.fasta', 'w').write('>r_sequence_1\\nACGT\\n')\n"
          "open(o + '.unique.fasta', 'w').write('>r_rep_1\\nACGT\\n')\n",
}


def run_extractor_runner(tmp_path, scripts, fake, umi="off"):
    d = tmp_path / "scripts"
    d.mkdir()
    shutil.copy(scripts / "spacer_extractor_runner.sh", d)
    (d / "spacerExtractor.py").write_text(FAKE_EXTRACTOR[fake])
    out = tmp_path / "out"
    (tmp_path / "in.fasta").write_text(">r1\nACGT\n")
    args = ["s", tmp_path / "in.fasta", out, "s", out / "s.all.fasta", out / "s.unique.fasta",
            tmp_path / "log", tmp_path / "status.tsv", umi, "10", "auto", "GAATTGAAAC", "GTCGTACTTT",
            "GTCGTACTTTACCTAAAAGGAATTGAAAC", "off", "off", "2", "off", "20", "180"]
    rc = subprocess.run(["bash", d / "spacer_extractor_runner.sh", *map(str, args)]).returncode
    status = dict(line.split("\t", 1) for line in (tmp_path / "status.tsv").read_text().splitlines())
    return rc, status["status"], out


def test_extractor_killed_midway_fails(tmp_path, scripts, python_on_path):
    rc, status, _ = run_extractor_runner(tmp_path, scripts, "killed")
    assert (rc, status) == (1, "tool_error")


def test_extractor_success(tmp_path, scripts, python_on_path):
    rc, status, _ = run_extractor_runner(tmp_path, scripts, "ok")
    assert (rc, status) == (0, "ok")


def test_no_lbc_is_soft_and_creates_all_declared_outputs(tmp_path, scripts, python_on_path):
    rc, status, out = run_extractor_runner(tmp_path, scripts, "no_lbc", umi="on")
    assert (rc, status) == (0, "no_lbc")
    for name in ("s.all.fasta", "s.unique.fasta", "s.umi.fasta"):
        assert (out / name).read_text() == ""


def test_spacer_counts_runner_writes_a_table_for_a_sample_without_spacers(tmp_path, scripts, python_on_path):
    (tmp_path / "s.all.fasta").write_text("")
    out = tmp_path / "s.spacer_counts.tsv.gz"
    rc = subprocess.run(["bash", str(scripts / "spacer_counts_runner.sh"), "s", str(tmp_path / "s.all.fasta"),
                         "", str(out), str(tmp_path / "log"), str(tmp_path / "status.tsv")]).returncode
    assert rc == 0
    with gzip.open(out, "rt") as f:
        assert f.read() == "spacer\tsample\tn_reads\tn_umis\n"


@pytest.mark.skipif(shutil.which("seqtk") is None, reason="needs seqtk")
def test_fastq_to_fasta_fails_on_truncated_input(tmp_path, scripts):
    data = gzip.compress(b"".join(b"@r%d\nACGTACGTAC\n+\nIIIIIIIIII\n" % i for i in range(2000)))
    (tmp_path / "in.fastq.gz").write_bytes(data[: len(data) // 2])
    rc = subprocess.run(["bash", str(scripts / "fastq_to_fasta_postcheck.sh"), "s", str(tmp_path / "in.fastq.gz"),
                         str(tmp_path / "out.fasta"), str(tmp_path / "log"), str(tmp_path / "status.tsv")]).returncode
    assert rc == 1
    assert not (tmp_path / "out.fasta").exists()
