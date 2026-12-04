from dataclasses import dataclass
from typing import Any

import pytest

from bedspec import Bed2
from bedspec import Bed3
from bedspec import Bed3N
from bedspec import Bed4
from bedspec import Bed6
from bedspec import Bed12
from bedspec import BedGraph
from bedspec import BedPE
from bedspec import BedStrand
from bedspec import NarrowPeak
from bedspec import SimpleBed
from bedspec import Territory


@pytest.mark.parametrize(
    ("start", "end", "region"),
    [
        (0, 1, "chr1:1-1"),
        (0, 10, "chr1:1-10"),
        (1_000, 2_000, "chr1:1001-2000"),
        (1_999, 2_000, "chr1:2000-2000"),
        (123_456_788, 123_456_789, "chr1:123456789-123456789"),
    ],
)
def test_a_simple_bed_formats_as_a_1_based_closed_region(start: int, end: int, region: str) -> None:
    """Test that a record's region starts one after its 0-based start and ends at its end."""
    assert Bed3("chr1", start=start, end=end).to_region() == region


@pytest.mark.parametrize("start", [0, 1_000])
def test_a_zero_length_record_does_not_format(start: int) -> None:
    """Test that a zero-length record raises, since htslib reads its region as another span."""
    with pytest.raises(ValueError, match="Cannot format a zero-length record"):
        _ = Bed3("chr1", start=start, end=start).to_region()


@pytest.mark.parametrize("refname", ["chr 1", "chr1\n", "\tchr1", "chr\x001", "{chr1}", "{chr1"])
def test_a_reference_name_that_does_not_read_back_does_not_format(refname: str) -> None:
    """Test that a name with whitespace, control characters, or a leading brace raises."""
    with pytest.raises(ValueError, match="Cannot format reference name"):
        _ = Bed3(refname, start=0, end=1).to_region()
    with pytest.raises(ValueError, match="Cannot format reference name"):
        _ = Bed2(refname, start=0).to_region()


@pytest.mark.parametrize(("start", "region"), [(0, "chr1:1-1"), (1_000, "chr1:1001-1001")])
def test_a_point_formats_with_both_ends(start: int, region: str) -> None:
    """Test that a point's region writes its one base as both its start and its end."""
    assert Bed2("chr1", start=start).to_region() == region


@pytest.mark.parametrize(
    "record",
    [
        Bed3N("chr1", start=1_000, end=2_000, extra=("x",)),
        Bed4("chr1", start=1_000, end=2_000, name="a"),
        Bed6("chr1", start=1_000, end=2_000, name="a", score=1, strand=BedStrand.Negative),
        BedGraph("chr1", start=1_000, end=2_000, value=0.5),
        NarrowPeak(
            "chr1",
            start=1_000,
            end=2_000,
            name=None,
            score=None,
            strand=BedStrand.Positive,
            signal_value=1.0,
            p_value=-1,
            q_value=-1,
            peak=-1,
        ),
        Bed12(
            "chr1",
            start=1_000,
            end=2_000,
            name=None,
            score=None,
            strand=BedStrand.Positive,
            thick_start=None,
            thick_end=None,
            item_rgb=None,
            block_count=2,
            block_sizes=(10, 20),
            block_starts=(0, 980),
        ),
    ],
)
def test_every_simple_bed_formats_its_whole_extent_without_strand(record: Any) -> None:
    """Test that every linear record formats from its start to its end, without its strand."""
    assert record.to_region() == "chr1:1001-2000"


def test_a_pair_formats_each_end_on_its_own() -> None:
    """Test that a pair has no one region, and that each of its ends has its own."""
    pair = BedPE(
        refname1="chr1",
        start1=10,
        end1=20,
        refname2="chr2",
        start2=30,
        end2=40,
        name=None,
        score=None,
        strand1=None,
        strand2=None,
    )
    assert not hasattr(pair, "to_region")
    assert (pair.bed1.to_region(), pair.bed2.to_region()) == ("chr1:11-20", "chr2:31-40")


def test_a_territory_yields_spans_that_format() -> None:
    """Test that the spans of a territory format as regions."""
    territory = Territory([Bed3("chr1", start=0, end=5), Bed3("chr1", start=5, end=9)])
    assert [span.to_region() for span in territory] == ["chr1:1-9"]


@pytest.mark.parametrize(
    ("region", "expected"),
    [
        ("chr1:1-1", Bed3("chr1", start=0, end=1)),
        ("chr1:1001-2000", Bed3("chr1", start=1_000, end=2_000)),
        ("chr1:1,001-2,000", Bed3("chr1", start=1_000, end=2_000)),
        ("chr1:1,000,000-1,000,001", Bed3("chr1", start=999_999, end=1_000_001)),
        ("chr1:0001-0010", Bed3("chr1", start=0, end=10)),
        (
            "chr1:999999999999999999-999999999999999999",
            Bed3("chr1", start=10**18 - 2, end=10**18 - 1),
        ),
        ("HLA-A*01:01:01:01:1-10", Bed3("HLA-A*01:01:01:01", start=0, end=10)),
        ("chr1:1-2:3-4", Bed3("chr1:1-2", start=2, end=4)),
        ("{chr1:1}:1-2", Bed3("chr1:1", start=0, end=2)),
        ("{chr1:1-2}:3-4", Bed3("chr1:1-2", start=2, end=4)),
        ("chrUn_KI270742v1:5-6", Bed3("chrUn_KI270742v1", start=4, end=6)),
    ],
)
def test_a_region_parses_to_a_0_based_half_open_record(region: str, expected: Bed3) -> None:
    """Test that a region parses to the record it formats from."""
    assert Bed3.from_region(region) == expected


@pytest.mark.parametrize(
    "record",
    [
        Bed3("chr1", start=0, end=1),
        Bed3("chr1", start=999, end=1_000),
        Bed3("chrM", start=16_568, end=16_569),
        Bed3("HLA-A*01:01:01:01", start=3, end=7),
    ],
)
def test_a_record_formats_and_parses_back_the_same(record: Bed3) -> None:
    """Test that formatting and then parsing a record returns it unchanged."""
    assert Bed3.from_region(record.to_region()) == record


def test_a_point_parses_back_as_its_one_base() -> None:
    """Test that a point's region parses to a 1-length record holding its base."""
    assert Bed3.from_region(Bed2("chr1", start=7).to_region()) == Bed3("chr1", start=7, end=8)


def test_a_subclass_parses_to_its_own_type() -> None:
    """Test that parsing a region from a subclass of BED3 builds that subclass."""
    record = Bed3N.from_region("chr1:1-2")
    assert type(record) is Bed3N
    assert record == Bed3N("chr1", start=0, end=2)


def test_a_subclass_parses_with_its_other_fields_as_keywords() -> None:
    """Test that a subclass with a required field takes that field as a keyword."""

    @dataclass(frozen=True)
    class Bed3Plus1(Bed3):
        my_custom_field: float | None

    record = Bed3Plus1.from_region("chr1:1-2", my_custom_field=0.1)
    assert record == Bed3Plus1("chr1", start=0, end=2, my_custom_field=0.1)
    with pytest.raises(TypeError, match="my_custom_field"):
        _ = Bed3Plus1.from_region("chr1:1-2")


def test_a_subclass_can_hold_a_region_field() -> None:
    """Test that a custom record may have a field called region with no default."""

    @dataclass(frozen=True)
    class Bed3Region(SimpleBed):
        refname: str
        start: int
        end: int
        region: str

    @dataclass(frozen=True)
    class Bed3PlusRegion(Bed3):
        region: str

    record = Bed3Region("chr1", 0, 2, region="promoter")
    assert record.region == "promoter"
    assert record.to_region() == "chr1:1-2"
    with pytest.raises(TypeError, match="region"):
        _ = Bed3PlusRegion("chr1", start=0, end=2)  # type: ignore[call-arg]  # pyright: ignore[reportCallIssue]
    parsed = Bed3PlusRegion.from_region("chr1:1-2", region="promoter")
    assert parsed == Bed3PlusRegion("chr1", start=0, end=2, region="promoter")
    assert parsed.to_region() == "chr1:1-2"


@pytest.mark.parametrize(
    "region",
    [
        "",
        "chr1",
        "chr1:",
        "chr1:100",
        "chr1:100-",
        "chr1:-100",
        ":1-2",
        "chr1:1-2:+",
        "chr1:1-2(+)",
        "chr1:1001+500",
        "chr1:+1-2",
        "chr1:1_000-2_000",
        "chr1: 1-2",
        "chr1:1-2 ",
        "chr1:١-٢",
        "chr1:,1-2",
        "chr1:1,-2",
        "chr1:1,00-2",
        "chr1:1,0000-2",
        "chr1:1000,000-2,000,000",
        "chr1:1e3-2e3",
        "chr1:1k-2k",
        "chr1:1M-2M",
        "chr1:1.5-2",
        "chr1:1000000000000000000-1000000000000000001",
        "chr1:1,000,000,000,000,000,000-1,000,000,000,000,000,001",
        "chr1:" + "9" * 5_000 + "-" + "9" * 5_000,
        " chr1:1-2",
        "chr1 :1-2",
        "chr 1:1-2",
        "chr1\t:1-2",
        "chr1\n:1-2",
        "chr\x001:1-2",
        "chr1:1-2\n",
        "{chr1:1-2",
        "{chr1}:1-2:3-4",
        "{chr1}x:1-2",
        "{}:1-2",
        "{chr 1}:1-2",
    ],
)
def test_a_malformed_region_raises(region: str) -> None:
    """Test that a string without a reference name, a start, and an end raises."""
    with pytest.raises(ValueError, match="Expected 'refname:start-end'"):
        _ = Bed3.from_region(region)


def test_a_region_starting_at_0_raises() -> None:
    """Test that a region with a 0 start, which is not 1-based, raises."""
    with pytest.raises(ValueError, match="start must be at least 1"):
        _ = Bed3.from_region("chr1:0-10")


@pytest.mark.parametrize("region", ["chr1:10-8", "chr1:1,001-999", "chr1:1001-1000", "chr1:1-0"])
def test_a_region_ending_before_its_start_raises(region: str) -> None:
    """Test that a region whose end is before its start, including an empty one, raises."""
    with pytest.raises(ValueError, match="end must not be before the start"):
        _ = Bed3.from_region(region)
