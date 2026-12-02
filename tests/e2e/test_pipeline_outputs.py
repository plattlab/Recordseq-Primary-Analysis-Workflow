"""
Checks the outputs of a pipeline run on the simulated data in .test/ against
the simulation truth (.test/expected/truth.json). Run by .test/run_e2e.sh,
which sets:

  RECORDSEQ_E2E_OUT   experimentfolder of the run
  RECORDSEQ_E2E_DATA  datafolder of the run
  RECORDSEQ_E2E_UMI   "on" or "off", as in the run's config

Without these variables (e.g. a plain `pytest tests/`) the module is skipped.

Expected counts are derived from the spacer positions in the truth file and
the reference GFFs:
- UMI off: genome/plasmid BAMs are deduplicated by (contig, strand, start,
  length), so a gene's count is the number of distinct such positions in it.
- UMI on: no position dedup in outputs/ (one record per distinct sequence);
  outputs_umi/ has one record per molecule (spacer + UMI).
"""
import csv
import gzip
import hashlib
import json
import os
import re
from collections import defaultdict
from pathlib import Path

import pytest

if "RECORDSEQ_E2E_OUT" not in os.environ:
    pytest.skip("end-to-end outputs not given (run .test/run_e2e.sh)", allow_module_level=True)

REPO = Path(__file__).resolve().parents[2]
TEST = REPO / ".test"
REF = TEST / "references"
TRUTH = json.loads((TEST / "expected" / "truth.json").read_text())
OUT = Path(os.environ["RECORDSEQ_E2E_OUT"])
DATA = Path(os.environ["RECORDSEQ_E2E_DATA"])
UMI = os.environ.get("RECORDSEQ_E2E_UMI", "off") == "on"

GENOME, PLASMID = "U00096.3", "pFS_0453"
SAMPLES = sorted(TRUTH["samples"])  # NC, S1, S10, S3
SPACER_SAMPLES = [s for s in SAMPLES if not TRUTH["samples"][s].get("negative_control")]


# ---------------------------------------------------------------- helpers

def features(gff, ftype, id_attr):
    """{id: [(start, end), ...]} of features of type ftype (1-based, inclusive)."""
    out = defaultdict(list)
    with open(gff) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != ftype:
                continue
            attrs = dict(a.split("=", 1) for a in c[8].split(";") if "=" in a)
            # as the pipeline counts it: without id_attr, the first of Name, gene, locus_tag, ID
            fid = attrs.get(id_attr) or next(
                (attrs[k] for k in ("Name", "gene", "locus_tag", "ID") if attrs.get(k)), None)
            if fid:
                out[fid].append((int(float(c[3])), int(float(c[4]))))
    return out


GENOME_GENES = features(REF / GENOME / f"{GENOME}.gff3", "gene", "gene")
GENOME_TUS = features(REF / GENOME / f"{GENOME}_V2_TU.gff3", "TU", "ID")
PLASMID_GENES = features(REF / PLASMID / f"{PLASMID}.gff3", "gene", "gene")


def overlapping(feats, start, length):
    end = start + length - 1
    return sorted(fid for fid, parts in feats.items() if any(s <= end and e >= start for s, e in parts))


def spacers(sample, contig=None):
    sp = TRUTH["samples"][sample]["spacers"]
    return [s for s in sp if contig is None or s["contig"] == contig]


def bam_records(sample, contig):
    """(start, length) of each record expected in the sample's genome/plasmid BAM."""
    sp = spacers(sample, contig)
    if UMI:  # no position dedup: one record per distinct extracted sequence
        return [(s["pos"], s["length"]) for s in sp]
    return [(pos, ln) for _strand, pos, ln in sorted({(s["strand"], s["pos"], s["length"]) for s in sp})]


def umi_records(sample, contig):
    """One record per molecule (spacer + UMI) in outputs_umi BAMs."""
    return [(s["pos"], s["length"]) for s in spacers(sample, contig) for _ in range(s["molecules"])]


def expected_matrix(records_of, contig, feats, fraction=False):
    exp = {s: defaultdict(float) for s in SAMPLES}
    for sample in SPACER_SAMPLES:
        for start, length in records_of(sample, contig):
            hit = overlapping(feats, start, length)
            for fid in hit:
                exp[sample][fid] += 1.0 / len(hit) if fraction else 1.0
    return exp


def read_matrix(path):
    with open(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    header, body = rows[0], rows[1:]
    assert header[:6] == ["Geneid", "Chr", "Start", "End", "Strand", "Length"], header
    samples = header[6:]
    return samples, {r[0]: dict(zip(samples, map(float, r[6:]))) for r in body}


def assert_matrix(path, expected, tol=0.0):
    samples, got = read_matrix(path)
    assert samples == [s for s in SAMPLES if s in samples], f"column order: {samples}"
    problems = []
    for fid, row in got.items():
        for s in samples:
            e = expected[s].get(fid, 0.0)
            if abs(row[s] - e) > tol:
                problems.append(f"{fid}/{s}: got {row[s]}, expected {e}")
    missing = [(s, f) for s in SPACER_SAMPLES for f in expected[s] if f not in got]
    assert not problems and not missing, "\n".join(problems + [f"missing feature {m}" for m in missing])
    return samples


def fasta(path):
    name, out = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:]
            elif name is not None:
                out.append((name, line))
    return out


def status(sample, step):
    text = (OUT / "status" / sample / f"{step}.tsv").read_text()
    if step == "bowtie_alignment":
        return text.split("\t")[2]
    return dict(line.split("\t", 1) for line in text.splitlines() if "\t" in line)["status"]


# ---------------------------------------------------------------- input handling

def test_datafolder_is_untouched():
    """Lane merging must not write to or delete from datafolder."""
    original = sorted(p.name for p in (TEST / "data").glob("*.fastq.gz"))
    assert sorted(p.name for p in DATA.iterdir()) == original
    for name in original:
        a = hashlib.md5((TEST / "data" / name).read_bytes()).hexdigest()
        b = hashlib.md5((DATA / name).read_bytes()).hexdigest()
        assert a == b, f"{name} changed"


def test_lanes_merged_per_sample_without_mixing():
    for sample in ("S1", "S10"):
        merged = OUT / "intermediates" / "mergedFastqs" / f"{sample}.fastq.gz"
        with gzip.open(merged, "rt") as f:
            names = [line.split()[0] for i, line in enumerate(f) if i % 4 == 0]
        assert len(names) == TRUTH["samples"][sample]["reads"]
        assert all(n.startswith(f"@{sample}.") for n in names), f"{sample} contains other samples' reads"


def test_sample_list():
    listed = (OUT / "intermediates" / "samples.txt").read_text().split()
    assert listed == SAMPLES


# ---------------------------------------------------------------- extraction

@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_lbc_detected(sample):
    first = (OUT / "outputs" / "spacers" / f"{sample}.LBC.txt").read_text().split("\t")[0]
    assert first == TRUTH["lbc"]


@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_unique_fasta_occurrences(sample):
    """_rep_N counts every occurrence of a spacer, at any position in the read."""
    got = {}
    for name, seq in fasta(OUT / "outputs" / "spacers" / f"{sample}.unique.fasta"):
        got[seq] = int(re.search(r"_rep_(\d+)$", name).group(1))
    expected = {s["seq"]: s["rank1_reads"] + s["rank2_reads"] for s in spacers(sample)}
    assert got == expected


@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_all_fasta_ranks(sample):
    ranks = defaultdict(lambda: [0, 0])
    for name, seq in fasta(OUT / "outputs" / "spacers" / f"{sample}.all.fasta"):
        ranks[seq][int(re.search(r"_sequence_(\d+)$", name).group(1)) - 1] += 1
    expected = {s["seq"]: [s["rank1_reads"], s["rank2_reads"]] for s in spacers(sample)}
    assert dict(ranks) == expected


@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_spacer_count_table(sample):
    """n_reads counts each read once, rank 1 only (it used to be doubled)."""
    with gzip.open(OUT / "outputs" / "spacers" / f"{sample}.spacer_counts.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    got = {r["spacer"]: (int(r["n_reads"]), r["n_umis"]) for r in rows}
    expected = {
        s["seq"]: (s["rank1_reads"], str(s["molecules"]) if UMI else "NA")
        for s in spacers(sample) if s["rank1_reads"]
    }
    # in UMI mode n_umis is the number of molecules; double reads carry no UMI
    assert got == expected


def test_merged_spacer_counts():
    with gzip.open(OUT / "outputs" / "spacers" / "_aggregate" / "spacer_counts.merged.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    totals = defaultdict(int)
    for sample in SPACER_SAMPLES:
        for s in spacers(sample):
            if s["rank1_reads"]:
                totals[s["seq"]] += s["rank1_reads"]
    assert {r["spacer"]: int(r["total_reads"]) for r in rows} == dict(totals)


def test_negative_control_is_soft_and_empty():
    assert status("NC", "spacer_extractor") == "no_lbc"
    assert (OUT / "outputs" / "spacers" / "NC.unique.fasta").read_text() == ""
    with gzip.open(OUT / "outputs" / "spacers" / "NC.spacer_counts.tsv.gz", "rt") as f:
        assert f.read() == "spacer\tsample\tn_reads\tn_umis\n"


@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_steps_report_ok(sample):
    for step in ("run_fastqc_trimmomatic", "fastq_to_fasta", "spacer_extractor", "spacer_counts"):
        assert status(sample, step) == "ok", step
    assert status(sample, "bowtie_alignment") == "ok"


def test_status_summary_counts_every_sample():
    """status/diagnosis_summary.txt, which run_e2e.sh writes as run_recordseq.sh does.
    The FASTQs are outside experimentfolder and S1/S10 are merged from lanes."""
    text = (OUT / "status" / "diagnosis_summary.txt").read_text()
    assert text.startswith("RUN STATUS: SUCCESS"), text[:300]
    m = re.search(r"Samples: (\d+) \| ok=(\d+) \| soft=(\d+) \| error=(\d+)", text)
    assert m, text[:300]
    total, ok, soft, error = map(int, m.groups())
    assert (total, error) == (len(SAMPLES), 0)


@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_info_and_debug_outputs(sample):
    sp = OUT / "outputs" / "spacers"
    info = (sp / f"{sample}.info.txt").read_text().splitlines()
    assert len(info) == 1 + len(spacers(sample))
    non_lbc = fasta(sp / f"{sample}.nonLBC.fasta")
    assert len(non_lbc) == TRUTH["samples"][sample]["junk_reads"]
    assert (sp / f"{sample}.LBC_noSpacers.fasta").exists()
    assert (OUT / "outputs" / "alignments" / "mergedSams" / f"{sample}.unmapped.sam").exists()


# ---------------------------------------------------------------- counting

def test_genome_gene_counts():
    """Dedup keeps genome/plasmid spacers at the same start, and both strands."""
    expected = expected_matrix(bam_records, GENOME, GENOME_GENES)
    samples = assert_matrix(OUT / "outputs" / "countsMatrices" / "genomeCounts.txt", expected)
    assert samples == SAMPLES  # the negative control is a column of zeros


def test_genome_tu_counts():
    expected = expected_matrix(bam_records, GENOME, GENOME_TUS, fraction=True)
    assert_matrix(OUT / "outputs" / "countsMatrices" / "genomeCounts_TU.txt", expected, tol=0.011)


def test_plasmid_gene_counts():
    expected = expected_matrix(bam_records, PLASMID, PLASMID_GENES)
    samples = assert_matrix(OUT / "outputs" / "countsMatrices" / f"{PLASMID}.txt", expected)
    # NC may be absent (no plasmid BAM) or a column of zeros (checked above)
    assert set(SPACER_SAMPLES) <= set(samples)


def test_summary_stats():
    with open(OUT / "outputs" / "countsMatrices" / "summaryStats.txt") as f:
        rows = {r["sampleName"]: r for r in csv.DictReader(f, delimiter="\t")}
    for sample in SPACER_SAMPLES:
        t = TRUTH["samples"][sample]
        r = rows[sample]
        assert int(r["totalReads"]) == t["reads"]
        assert int(r["nonLBCReads"]) == t["junk_reads"]
        assert int(r["identifiedSpacers"]) == sum(s["rank1_reads"] + s["rank2_reads"] for s in t["spacers"])
        assert int(r["uniqueSpacers"]) == len(t["spacers"])
        assert int(r["multiSequenceReads"]) == t["double_reads"]
        assert int(r["genomeCounts"]) == len(bam_records(sample, GENOME))
        assert int(r["plasmidCounts"]) == len(bam_records(sample, PLASMID))


# ---------------------------------------------------------------- UMI mode

umi_only = pytest.mark.skipif(not UMI, reason="UMI mode only")


@umi_only
@pytest.mark.parametrize("sample", SPACER_SAMPLES)
def test_umi_files_copied_not_moved(sample):
    assert (OUT / "outputs" / "spacers" / f"{sample}.umi.fasta").stat().st_size > 0
    assert (OUT / "outputs_umi" / "spacers" / f"{sample}.umi.fasta").stat().st_size > 0
    info = (OUT / "outputs" / "spacers" / f"{sample}.umi.info.txt").read_text().splitlines()
    assert len(info) == 1 + sum(s["molecules"] for s in spacers(sample))


@umi_only
def test_umi_gene_counts():
    expected = expected_matrix(umi_records, GENOME, GENOME_GENES)
    assert_matrix(OUT / "outputs_umi" / "countsMatrices" / "genomeCounts.txt", expected)


@umi_only
def test_umi_plasmid_counts():
    expected = expected_matrix(umi_records, PLASMID, PLASMID_GENES)
    samples = assert_matrix(OUT / "outputs_umi" / "countsMatrices" / f"{PLASMID}.txt", expected)
    assert set(SPACER_SAMPLES) <= set(samples)
