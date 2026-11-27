"""find_plasmid_reference: plasmid reference folder for a sample."""
from utilities import find_plasmid_reference


def folders(d, *names):
    for n in names:
        (d / n).mkdir()
    return str(d)


def test_exact_folder_name_not_prefix(tmp_path):
    path = folders(tmp_path, "pFS_04531", "pFS_0453", "U00096.3", "U00096.3.pFS_0453")
    assert find_plasmid_reference("pFS_0453", "sampleA", path) == "pFS_0453"


def test_longest_configured_name_in_sample_wins(tmp_path):
    path = folders(tmp_path, "pFS_045", "pFS_0453")
    assert find_plasmid_reference("pFS_045,pFS_0453", "x_pFS_0453_y", path) == "pFS_0453"
    assert find_plasmid_reference("pFS_0453,pFS_045", "x_pFS_045_y", path) == "pFS_045"


def test_underscore_variant(tmp_path):
    path = folders(tmp_path, "pFS_0453")
    assert find_plasmid_reference("pFS0453", "sample", path) == "pFS_0453"


def test_without_match_the_first_plasmid_is_used(tmp_path):
    path = folders(tmp_path, "pFS_0453", "pFS_1113")
    assert find_plasmid_reference("pFS_1113,pFS_0453", "sample", path) == "pFS_1113"


def test_missing_folder_gives_none(tmp_path):
    path = folders(tmp_path, "pFS_04531")
    assert find_plasmid_reference("pFS_0453", "sample", path) is None
