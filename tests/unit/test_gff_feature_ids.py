"""featureCounts skips features without the attribute it groups by; gff_with_feature_ids fills it in."""
from utilities import gff_with_feature_ids

GFF = (
    "p1\tGeneious\tgene\t1\t100\t.\t+\t.\tName=Kan;gene=KanR\n"
    "p1\tGeneious\tgene\t200\t300\t.\t+\t.\tName=ROP\n"
    "p1\tGeneious\texon\t200\t300\t.\t+\t.\tName=ROP;exon_id=ROP\n"
    "p1\tGeneious\tgene\t400\t500\t.\t+\t.\tlocus_tag=p1_04;ID=gene-4\n"
    "p1\tGeneious\tgene\t600\t700\t.\t+\t.\tnote=nameless\n"
)


def test_complete_gff_is_used_as_is(tmp_path):
    gff = tmp_path / "p1.gff3"
    gff.write_text("p1\tx\tgene\t1\t100\t.\t+\t.\tgene=KanR\n")
    assert gff_with_feature_ids(str(gff), "gene", "gene", str(tmp_path / "out")) == str(gff)
    assert not (tmp_path / "out").exists()


def test_missing_attribute_is_filled_in_a_copy(tmp_path):
    gff = tmp_path / "p1.gff3"
    gff.write_text(GFF)
    out = gff_with_feature_ids(str(gff), "gene", "gene", str(tmp_path / "out"))
    assert out != str(gff) and gff.read_text() == GFF  # the reference is not changed
    lines = open(out).read().splitlines()
    assert lines[0].endswith("Name=Kan;gene=KanR")  # had it already
    assert lines[1].endswith("Name=ROP;gene=ROP")  # taken from Name
    assert lines[2].endswith("Name=ROP;exon_id=ROP")  # other feature types untouched
    assert lines[3].endswith("locus_tag=p1_04;ID=gene-4;gene=p1_04")  # locus_tag before ID
    assert lines[4].endswith("note=nameless")  # nothing to take it from: left as is
