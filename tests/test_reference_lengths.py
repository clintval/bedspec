"""Tests of the lengths of the reference sequences of a genome."""

import gzip
import struct
from pathlib import Path

import pytest

from bedspec import Bed3
from bedspec import Bed6
from bedspec import Bed9
from bedspec import BedStrand
from bedspec import ReferenceLengths
from bedspec import ReferenceOrder
from bedspec import Territory

LENGTHS = ReferenceLengths(lengths={"chr2": 100, "chr1": 200})

HEADER = "@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:100\tUR:file:/ref.fa\n@SQ\tSN:chr1\tLN:200\n"


def write_bam_header(path: Path, references: list[tuple[str, int]]) -> None:
    """Write a BAM file holding only a header with these references."""
    body = b"BAM\x01" + struct.pack("<i", 0) + struct.pack("<i", len(references))
    for name, length in references:
        encoded = name.encode() + b"\x00"
        body += struct.pack("<i", len(encoded)) + encoded + struct.pack("<i", length)
    _ = path.write_bytes(gzip.compress(body))


def test_lengths_are_a_mapping_in_the_order_given() -> None:
    """Test that lengths are looked up by name and iterate their names in the order given."""
    assert LENGTHS["chr1"] == 200
    assert list(LENGTHS) == ["chr2", "chr1"]
    assert len(LENGTHS) == 2
    assert "chr2" in LENGTHS
    assert "chr3" not in LENGTHS
    assert LENGTHS.get("chr3") is None
    assert sum(LENGTHS.values()) == 300
    with pytest.raises(KeyError):
        _ = LENGTHS["chr3"]


def test_lengths_are_built_from_pairs() -> None:
    """Test that lengths are built from pairs of a name and a length as from a mapping."""
    assert ReferenceLengths(lengths=[("chr2", 100), ("chr1", 200)]) == LENGTHS


def test_lengths_are_equal_only_in_the_same_order() -> None:
    """Test that lengths equal a mapping of the same references only in the same order."""
    assert LENGTHS == {"chr2": 100, "chr1": 200}
    assert LENGTHS != {"chr1": 200, "chr2": 100}
    assert LENGTHS != ReferenceLengths(lengths={"chr1": 200, "chr2": 100})
    assert LENGTHS != [("chr2", 100), ("chr1", 200)]
    assert hash(LENGTHS) == hash(ReferenceLengths(lengths=LENGTHS))
    assert eval(repr(LENGTHS)) == LENGTHS  # noqa: S307


@pytest.mark.parametrize(
    ("lengths", "message"),
    [
        ([("chr1", 1), ("chr1", 2)], "'chr1' is given twice"),
        ([("", 1)], "must have a name"),
        ([("chr1", -1)], "'chr1' has a negative length"),
    ],
)
def test_a_reference_given_twice_unnamed_or_of_negative_length_raises(
    lengths: list[tuple[str, int]], message: str
) -> None:
    """Test that a reference given twice, with no name, or of a negative length raises."""
    with pytest.raises(ValueError, match=message):
        _ = ReferenceLengths(lengths=lengths)


def test_lengths_order_records_by_their_references() -> None:
    """Test that a reference order built from lengths sorts records in their order."""
    records = [Bed3("chr1", start=2, end=3), Bed3("chr2", start=7, end=8)]
    assert sorted(records, key=ReferenceOrder(LENGTHS)) == records[::-1]


def test_a_record_within_its_reference_is_not_clamped() -> None:
    """Test that a record ending at or before the end of its reference is returned as it is."""
    record = Bed3("chr2", start=90, end=100)
    assert LENGTHS.clamp(feature=record) is record


def test_a_record_past_the_end_of_its_reference_is_clamped_keeping_its_type() -> None:
    """Test that a record running past its reference ends at its end and keeps its fields."""
    record = Bed6("chr2", start=90, end=150, name="a", score=5, strand=BedStrand.Negative)
    clamped = LENGTHS.clamp(feature=record)
    assert clamped == Bed6("chr2", start=90, end=100, name="a", score=5, strand=BedStrand.Negative)
    assert LENGTHS.clamp(feature=Bed3("chr2", start=100, end=110)) == Bed3(
        "chr2", start=100, end=100
    )


def test_clamping_a_record_on_another_reference_or_past_the_end_raises() -> None:
    """Test that clamping a record on an unknown reference, or starting past its end, raises."""
    with pytest.raises(ValueError, match="'chr3' is not one of these"):
        _ = LENGTHS.clamp(feature=Bed3("chr3", start=0, end=1))
    with pytest.raises(ValueError, match="starts past the end of 'chr2' at 100"):
        _ = LENGTHS.clamp(feature=Bed3("chr2", start=101, end=110))


def test_clamping_a_record_whose_thick_part_runs_past_the_end_raises() -> None:
    """Test that a clamped record is checked, so a thick part past its new end raises."""
    record = Bed9(
        "chr2",
        start=90,
        end=150,
        name=None,
        score=None,
        strand=None,
        thick_start=95,
        thick_end=140,
        item_rgb=None,
    )
    with pytest.raises(ValueError, match="thick_end <= end"):
        _ = LENGTHS.clamp(feature=record)


def test_the_territory_of_lengths_holds_every_base_of_every_reference() -> None:
    """Test that the territory of lengths is each reference from its start to its end."""
    genome = LENGTHS.territory()
    assert genome == Territory([Bed3("chr2", start=0, end=100), Bed3("chr1", start=0, end=200)])
    assert genome.length == 300
    assert Bed3("chr2", start=90, end=100) in genome
    assert Bed3("chr2", start=90, end=101) not in genome
    assert Bed3("chr3", start=0, end=1) not in genome
    assert list(ReferenceLengths(lengths={"chrM": 0}).territory()) == []


@pytest.mark.parametrize(
    ("name", "content"),
    [
        ("reference.fa.fai", "chr2\t100\t6\t60\t61\nchr1\t200\t114\t60\t61\n\n"),
        ("reference.dict", HEADER),
        ("alignments.sam", HEADER + "read\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"),
        ("alignments.bam", None),
    ],
)
def test_lengths_are_read_from_an_index_a_dictionary_or_an_alignment_header(
    tmp_path: Path, name: str, content: str | None
) -> None:
    """Test that lengths are read from a FASTA index, a sequence dictionary, or a SAM or BAM."""
    path = tmp_path / name
    if content is None:
        write_bam_header(path, [("chr2", 100), ("chr1", 200)])
    else:
        _ = path.write_text(content)
    assert ReferenceLengths.from_path(path=path) == LENGTHS
    assert ReferenceLengths.from_path(path=str(path)) == LENGTHS


@pytest.mark.parametrize("name", ["reference.fa", "reference.fasta.gz"])
def test_lengths_of_a_fasta_are_read_from_the_index_or_dictionary_beside_it(
    tmp_path: Path, name: str
) -> None:
    """Test that the lengths of a FASTA are read from its index beside it, or its dictionary."""
    fasta = tmp_path / name
    _ = fasta.write_text(">chr2\nAC\n>chr1\nGT\n")
    with pytest.raises(ValueError, match="samtools faidx"):
        _ = ReferenceLengths.from_path(path=fasta)
    _ = (tmp_path / "reference.dict").write_text(HEADER)
    assert ReferenceLengths.from_path(path=fasta) == LENGTHS
    _ = (tmp_path / f"{name}.fai").write_text("chr1\t2\t6\t2\t3\nchr2\t2\t15\t2\t3\n")
    assert ReferenceLengths.from_path(path=fasta) == {"chr1": 2, "chr2": 2}


def test_a_dictionary_reference_with_no_length_raises(tmp_path: Path) -> None:
    """Test that a sequence dictionary holding a reference with no length raises naming it."""
    dictionary = tmp_path / "reference.dict"
    _ = dictionary.write_text("@HD\tVN:1.6\n@SQ\tSN:chr1\n")
    with pytest.raises(ValueError, match=r"reference\.dict has no SN or LN"):
        _ = ReferenceLengths.from_path(path=dictionary)


def test_lengths_of_another_kind_of_file_raise(tmp_path: Path) -> None:
    """Test that reading lengths from a file of another kind raises naming it."""
    other = tmp_path / "names.txt"
    _ = other.write_text("chr1\n")
    with pytest.raises(ValueError, match=r"Cannot read the references of .*names\.txt"):
        _ = ReferenceLengths.from_path(path=other)
