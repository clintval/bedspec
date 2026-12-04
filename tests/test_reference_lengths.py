"""Tests of the lengths of the reference sequences of a genome."""

import gzip
import struct
from pathlib import Path
from typing import Any

import pytest

from bedspec import Bed3
from bedspec import Bed6
from bedspec import Bed9
from bedspec import Bed12
from bedspec import BedStrand
from bedspec import NarrowPeak
from bedspec import ReferenceLengths
from bedspec import ReferenceOrder
from bedspec import Territory

LENGTHS = ReferenceLengths({"chr2": 100, "chr1": 200})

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
    assert ReferenceLengths([("chr2", 100), ("chr1", 200)]) == LENGTHS


def test_lengths_are_equal_only_in_the_same_order() -> None:
    """Test that lengths equal other lengths of the same references only in the same order."""
    assert LENGTHS == ReferenceLengths(LENGTHS)
    assert LENGTHS != ReferenceLengths({"chr1": 200, "chr2": 100})
    assert LENGTHS != ReferenceLengths({"chr2": 100, "chr1": 201})
    assert hash(LENGTHS) == hash(ReferenceLengths(LENGTHS))
    assert eval(repr(LENGTHS)) == LENGTHS  # noqa: S307


@pytest.mark.parametrize(
    "other",
    [{"chr2": 100, "chr1": 200}, {"chr1": 200, "chr2": 100}, [("chr2", 100), ("chr1", 200)]],
)
def test_lengths_never_equal_another_kind_of_mapping_either_way(other: object) -> None:
    """Test that lengths are unequal to a dict or list of pairs, compared from either side."""
    assert LENGTHS != other
    assert other != LENGTHS
    assert dict(LENGTHS) == {"chr1": 200, "chr2": 100}


@pytest.mark.parametrize("length", [1.0, True, "1", None])
def test_a_length_that_is_not_an_int_raises(length: Any) -> None:
    """Test that a float, a boolean, or another kind of length raises a type error."""
    with pytest.raises(TypeError, match="The length of 'chr1' must be an int"):
        _ = ReferenceLengths([("chr1", length)])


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
        _ = ReferenceLengths(lengths)


def test_lengths_order_records_by_their_references() -> None:
    """Test that a reference order built from lengths sorts records in their order."""
    records = [Bed3("chr1", start=2, end=3), Bed3("chr2", start=7, end=8)]
    assert sorted(records, key=ReferenceOrder(LENGTHS)) == records[::-1]


def test_a_record_within_its_reference_is_not_clamped() -> None:
    """Test that a record ending at or before the end of its reference is returned as it is."""
    record = Bed3("chr2", start=90, end=100)
    assert LENGTHS.clamp(record) is record


def test_a_record_past_the_end_of_its_reference_is_clamped_keeping_its_type() -> None:
    """Test that a record running past its reference ends at its end and keeps its fields."""
    record = Bed6("chr2", start=90, end=150, name="a", score=5, strand=BedStrand.Negative)
    clamped = LENGTHS.clamp(record)
    assert clamped == Bed6("chr2", start=90, end=100, name="a", score=5, strand=BedStrand.Negative)
    assert LENGTHS.clamp(Bed3("chr2", start=99, end=110)) == Bed3("chr2", start=99, end=100)


def test_a_zero_length_record_at_the_end_of_its_reference_is_not_clamped() -> None:
    """Test that a zero-length record at the end of its reference is returned as it is."""
    record = Bed3("chr2", start=100, end=100)
    assert LENGTHS.clamp(record) is record


@pytest.mark.parametrize(
    ("record", "message"),
    [
        (Bed3("chr3", start=0, end=1), "'chr3' is not one of these"),
        (Bed3("chr2", start=100, end=110), "wholly past the end of 'chr2' at 100"),
        (Bed3("chr2", start=101, end=110), "wholly past the end of 'chr2' at 100"),
    ],
)
def test_clamping_a_record_on_another_reference_or_wholly_past_the_end_raises(
    record: Bed3, message: str
) -> None:
    """Test that clamping a record on an unknown reference, or wholly past its end, raises."""
    with pytest.raises(ValueError, match=message):
        _ = LENGTHS.clamp(record)


def make_bed9(*, end: int, thick_start: int, thick_end: int) -> Bed9:
    """Make a BED9 record on chr2 starting at 90 with this end and thick part."""
    return Bed9(
        "chr2",
        start=90,
        end=end,
        name=None,
        score=None,
        strand=None,
        thick_start=thick_start,
        thick_end=thick_end,
        item_rgb=None,
    )


@pytest.mark.parametrize(
    ("thick_start", "thick_end", "clamped"), [(95, 140, (95, 100)), (120, 140, (100, 100))]
)
def test_clamping_a_record_whose_thick_part_runs_past_the_end_clamps_it_too(
    thick_start: int, thick_end: int, clamped: tuple[int, int]
) -> None:
    """Test that the thick part of a clamped record is clamped to the end of its reference."""
    record = make_bed9(end=150, thick_start=thick_start, thick_end=thick_end)
    expected = make_bed9(end=100, thick_start=clamped[0], thick_end=clamped[1])
    assert LENGTHS.clamp(record) == expected


def test_clamping_a_record_keeps_a_thick_part_within_the_reference() -> None:
    """Test that a thick part ending within the reference is kept as it is when clamping."""
    record = make_bed9(end=150, thick_start=92, thick_end=98)
    assert LENGTHS.clamp(record) == make_bed9(end=100, thick_start=92, thick_end=98)


def test_clamping_a_bed12_with_blocks_past_the_end_raises() -> None:
    """Test that clamping a BED12 whose last block ends past the reference raises clearly."""
    record = Bed12(
        "chr2",
        start=90,
        end=150,
        name=None,
        score=None,
        strand=None,
        thick_start=None,
        thick_end=None,
        item_rgb=None,
        block_count=2,
        block_sizes=(5, 10),
        block_starts=(0, 50),
    )
    with pytest.raises(ValueError, match=r"Clamping Bed12\(.*\) to the end of 'chr2' at 100"):
        _ = LENGTHS.clamp(record)


def test_clamping_a_narrow_peak_with_its_summit_past_the_end_raises() -> None:
    """Test that clamping a narrowPeak whose summit is past the reference raises clearly."""
    record = NarrowPeak(
        "chr2",
        start=90,
        end=150,
        name=None,
        score=None,
        strand=None,
        signal_value=1.0,
        p_value=-1,
        q_value=-1,
        peak=20,
    )
    with pytest.raises(ValueError, match="makes an invalid record: peak must be -1"):
        _ = LENGTHS.clamp(record)
    within = NarrowPeak(
        "chr2",
        start=90,
        end=150,
        name=None,
        score=None,
        strand=None,
        signal_value=1.0,
        p_value=-1,
        q_value=-1,
        peak=5,
    )
    assert LENGTHS.clamp(within).end == 100


def test_clamping_on_a_zero_length_reference() -> None:
    """Test that a record on a zero-length reference is kept only if it is zero-length at 0."""
    empty = ReferenceLengths({"chrM": 0})
    record = Bed3("chrM", start=0, end=0)
    assert empty.clamp(record) is record
    with pytest.raises(ValueError, match="wholly past the end of 'chrM' at 0"):
        _ = empty.clamp(Bed3("chrM", start=0, end=5))


def test_the_territory_of_lengths_holds_every_base_of_every_reference() -> None:
    """Test that the territory of lengths is each reference from its start to its end."""
    genome = LENGTHS.territory()
    assert genome == Territory([Bed3("chr2", start=0, end=100), Bed3("chr1", start=0, end=200)])
    assert genome.length == 300
    assert Bed3("chr2", start=90, end=100) in genome
    assert Bed3("chr2", start=90, end=101) not in genome
    assert Bed3("chr3", start=0, end=1) not in genome
    assert Bed3("chr2", start=100, end=100) in genome


def test_the_territory_of_a_zero_length_reference_holds_nothing() -> None:
    """Test that a zero-length reference holds no bases, so not even a zero-length record."""
    genome = ReferenceLengths({"chrM": 0, "chr1": 10}).territory()
    assert list(genome) == [Bed3("chr1", start=0, end=10)]
    assert Bed3("chrM", start=0, end=0) not in genome
    assert Bed3("chr1", start=10, end=10) in genome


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
    assert ReferenceLengths.from_path(path) == LENGTHS
    assert ReferenceLengths.from_path(str(path)) == LENGTHS


@pytest.mark.parametrize("name", ["reference.fa", "reference.fasta.gz"])
def test_lengths_of_a_fasta_are_read_from_the_index_or_dictionary_beside_it(
    tmp_path: Path, name: str
) -> None:
    """Test that the lengths of a FASTA are read from its index beside it, or its dictionary."""
    fasta = tmp_path / name
    _ = fasta.write_text(">chr2\nAC\n>chr1\nGT\n")
    with pytest.raises(ValueError, match="samtools faidx"):
        _ = ReferenceLengths.from_path(fasta)
    _ = (tmp_path / "reference.dict").write_text(HEADER)
    assert ReferenceLengths.from_path(fasta) == LENGTHS
    _ = (tmp_path / f"{name}.fai").write_text("chr1\t2\t6\t2\t3\nchr2\t2\t15\t2\t3\n")
    assert ReferenceLengths.from_path(fasta) == ReferenceLengths({"chr1": 2, "chr2": 2})


@pytest.mark.parametrize(
    ("name", "content", "message"),
    [
        ("reference.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\n", "Line 2 of .*has no SN or LN"),
        ("reference.dict", "@SQ\tSN:chr1\tLN:ten\n", "Line 1 of .*not an integer"),
        ("reference.dict", "@SQ\tSN:\tLN:10\n", "Line 1 of .*no name"),
        ("reference.fa.fai", "chr1\t10\nchr2\n", "Line 2 of .*no tab-separated length"),
        ("reference.fa.fai", "chr1 10 6 60 61\n", "Line 1 of .*no tab-separated length"),
        ("reference.fa.fai", "chr1\t10.5\t6\t60\t61\n", "Line 1 of .*not an integer"),
        ("reference.fa.fai", "\t10\t6\t60\t61\n", "Line 1 of .*no name"),
    ],
)
def test_a_malformed_index_or_dictionary_line_raises_with_its_path_and_line(
    tmp_path: Path, name: str, content: str, message: str
) -> None:
    """Test that a malformed line of an index or dictionary raises with the path and line number."""
    path = tmp_path / name
    _ = path.write_text(content)
    with pytest.raises(ValueError, match=message) as error:
        _ = ReferenceLengths.from_path(path)
    assert str(path) in str(error.value)


def test_only_sq_lines_of_a_header_are_read_as_references(tmp_path: Path) -> None:
    """Test that a header line beginning with @SQ but of another type is not read."""
    dictionary = tmp_path / "reference.dict"
    _ = dictionary.write_text("@SQX\tSN:chr9\n" + HEADER)
    assert ReferenceLengths.from_path(dictionary) == LENGTHS


def test_lengths_of_another_kind_of_file_raise(tmp_path: Path) -> None:
    """Test that reading lengths from a file of another kind raises with its path."""
    other = tmp_path / "names.txt"
    _ = other.write_text("chr1\n")
    with pytest.raises(ValueError, match=r"Cannot read the references of .*names\.txt"):
        _ = ReferenceLengths.from_path(other)
