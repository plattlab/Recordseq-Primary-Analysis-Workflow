"""find_lane_groups: which per-lane FASTQs belong to the same sample."""
import pytest

from utilities import find_lane_groups


def make(d, *names):
    for n in names:
        (d / n).write_bytes(b"\x1f\x8b")
    return d


def names(groups):
    return {s: [p.rsplit("/", 1)[1] for p in files] for s, files in groups.items()}


def test_s1_and_s10_stay_apart(tmp_path):
    make(tmp_path, "S1_L001.fastq.gz", "S1_L002.fastq.gz", "S10_L001.fastq.gz", "S10_L002.fastq.gz")
    assert names(find_lane_groups(str(tmp_path), "_LX")) == {
        "S1": ["S1_L001.fastq.gz", "S1_L002.fastq.gz"],
        "S10": ["S10_L001.fastq.gz", "S10_L002.fastq.gz"],
    }


def test_illumina_names(tmp_path):
    make(tmp_path, "Ctrl_A_S1_L001_R1_001.fastq.gz", "Ctrl_A_S1_L002_R1_001.fastq.gz")
    assert names(find_lane_groups(str(tmp_path), "_LX")) == {
        "Ctrl_A_S1": ["Ctrl_A_S1_L001_R1_001.fastq.gz", "Ctrl_A_S1_L002_R1_001.fastq.gz"]
    }


def test_last_lane_token_is_used(tmp_path):
    make(tmp_path, "Mouse_L2_S5_L001.fastq.gz", "Mouse_L2_S5_L002.fastq.gz", "Mouse_L3_S6_L001.fastq.gz",
         "Mouse_L3_S6_L002.fastq.gz")
    assert sorted(find_lane_groups(str(tmp_path), "_LX")) == ["Mouse_L2_S5", "Mouse_L3_S6"]


def test_r1_and_r2_of_a_sample_are_refused(tmp_path):
    make(tmp_path, "S1_L001_R1.fastq.gz", "S1_L002_R1.fastq.gz", "S1_L001_R2.fastq.gz", "S1_L002_R2.fastq.gz")
    with pytest.raises(ValueError, match="R1 and R2"):
        find_lane_groups(str(tmp_path), "_LX")


def test_single_lane_file_is_not_a_group(tmp_path):
    make(tmp_path, "S1_L001.fastq.gz", "S2.fastq.gz")
    assert find_lane_groups(str(tmp_path), "_LX") == {}


def test_merged_file_next_to_lane_files_is_refused(tmp_path):
    make(tmp_path, "S1.fastq.gz", "S1_L001.fastq.gz", "S1_L002.fastq.gz")
    with pytest.raises(ValueError, match="both"):
        find_lane_groups(str(tmp_path), "_LX")


def test_lowercase_placeholder_and_any_number_of_digits(tmp_path):
    make(tmp_path, "S1_L1.fastq.gz", "S1_L2.fastq.gz")
    assert list(find_lane_groups(str(tmp_path), "_Lx")) == ["S1"]


def test_folder_is_not_changed(tmp_path):
    make(tmp_path, "S1_L001.fastq.gz", "S1_L002.fastq.gz")
    before = sorted(p.name for p in tmp_path.iterdir())
    find_lane_groups(str(tmp_path), "_LX")
    assert sorted(p.name for p in tmp_path.iterdir()) == before
