"""The run summary (aggregate_status.py) must count the run's samples, wherever
datafolder is and whether lanes were merged, so failed samples are reported."""
import re
import subprocess
import sys

RULES = ["run_fastqc_trimmomatic", "fastq_to_fasta", "spacer_extractor", "spacer_counts", "bowtie_alignment"]


def write_status(exp, sample, rule, status="ok", severity=""):
    d = exp / "status" / sample
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{rule}.tsv").write_text(
        f"sample\t{sample}\nrule\t{rule}\nstatus\t{status}\nseverity\t{severity}\n"
        f"reason\t\ntimestamp\t2026-12-01T00:00:00Z\njob_slurm_id\t\n"
    )


def make_run(tmp_path, samples, data_files):
    """A finished run whose FASTQs are in a datafolder outside experimentfolder."""
    exp, repo, data = tmp_path / "exp", tmp_path / "repo", tmp_path / "data"
    data.mkdir()
    for f in data_files:
        (data / f).write_bytes(b"")
    (repo / "config").mkdir(parents=True)
    (repo / "config" / "config.yaml").write_text(f"datafolder: '{data}'\n")
    for s in samples:
        for r in RULES:
            write_status(exp, s, r)
    counts = exp / "outputs" / "countsMatrices"
    counts.mkdir(parents=True)
    (counts / "genomeCounts.txt").write_text("Geneid\n")
    return exp, repo


def summarize(scripts, exp, repo):
    subprocess.run(
        [sys.executable, str(scripts / "aggregate_status.py"),
         "--experiment", str(exp), "--status-dir", "status", "--repo-root", str(repo)],
        check=True, capture_output=True, text=True,
    )
    text = (exp / "status" / "diagnosis_summary.txt").read_text()
    m = re.search(r"Samples: (\d+) \| ok=(\d+) \| soft=(\d+) \| error=(\d+)", text)
    assert m, text
    return text, tuple(int(x) for x in m.groups())


def test_samples_come_from_the_run_sample_list(tmp_path, scripts):
    # S1 was merged from two lane files; the FASTQs are not in experimentfolder/fastqs
    exp, repo = make_run(tmp_path, ["S1", "S3"], ["S1_L001.fastq.gz", "S1_L002.fastq.gz", "S3.fastq.gz"])
    (exp / "intermediates").mkdir()
    (exp / "intermediates" / "samples.txt").write_text("S1\nS3\n")
    text, counts = summarize(scripts, exp, repo)
    assert counts == (2, 2, 0, 0)
    assert text.startswith("RUN STATUS: SUCCESS")


def test_a_failed_sample_is_reported(tmp_path, scripts):
    exp, repo = make_run(tmp_path, ["S1", "S3"], ["S1_L001.fastq.gz", "S1_L002.fastq.gz", "S3.fastq.gz"])
    (exp / "intermediates").mkdir()
    (exp / "intermediates" / "samples.txt").write_text("S1\nS3\n")
    write_status(exp, "S3", "bowtie_alignment", status="tool_error", severity="hard")
    text, counts = summarize(scripts, exp, repo)
    assert counts == (2, 1, 0, 1)
    assert not text.startswith("RUN STATUS: SUCCESS")


def test_without_sample_list_the_experiment_fastqs_are_used(tmp_path, scripts):
    # runs of older versions: no intermediates/samples.txt
    exp, repo = make_run(tmp_path, ["S1"], [])
    (exp / "fastqs").mkdir()
    (exp / "fastqs" / "S1.fastq.gz").write_bytes(b"")
    _, counts = summarize(scripts, exp, repo)
    assert counts == (1, 1, 0, 0)
