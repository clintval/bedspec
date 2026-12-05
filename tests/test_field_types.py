import re
from dataclasses import fields
from dataclasses import replace
from io import StringIO
from typing import Any
from typing import cast

import pytest

import bedspec
from bedspec import Bed2
from bedspec import Bed3
from bedspec import Bed3N
from bedspec import Bed4
from bedspec import Bed4N
from bedspec import Bed5
from bedspec import Bed5N
from bedspec import Bed6
from bedspec import Bed6N
from bedspec import Bed9
from bedspec import Bed9N
from bedspec import Bed12
from bedspec import Bed12N
from bedspec import BedColor
from bedspec import BedGraph
from bedspec import BedLike
from bedspec import BedPE
from bedspec import BedReader
from bedspec import BedStrand
from bedspec import BroadPeak
from bedspec import GappedPeak
from bedspec import NarrowPeak
from bedspec import PairBed
from bedspec import PointBed
from bedspec import SimpleBed

SPAN: dict[str, Any] = {"refname": "chr1", "start": 1, "end": 10}
BED6: dict[str, Any] = SPAN | {"name": "a", "score": 5, "strand": BedStrand.Positive}
BED9: dict[str, Any] = BED6 | {"thick_start": 1, "thick_end": 10, "item_rgb": BedColor(255, 0, 0)}
BED12: dict[str, Any] = BED9 | {"block_count": 2, "block_sizes": (2, 3), "block_starts": (0, 6)}
SIGNAL: dict[str, Any] = {"signal_value": 2.0, "p_value": -1.0, "q_value": -1.0}

VALID: dict[type[BedLike], dict[str, Any]] = {
    Bed2: {"refname": "chr1", "start": 1},
    Bed3: SPAN,
    Bed4: SPAN | {"name": "a"},
    Bed5: SPAN | {"name": "a", "score": 5},
    Bed6: BED6,
    Bed9: BED9,
    Bed12: BED12,
    Bed3N: SPAN | {"extra": ("x",)},
    Bed4N: SPAN | {"name": "a", "extra": ("x",)},
    Bed5N: SPAN | {"name": "a", "score": 5, "extra": ("x",)},
    Bed6N: BED6 | {"extra": ("x",)},
    Bed9N: BED9 | {"extra": ("x",)},
    Bed12N: BED12 | {"extra": ("x",)},
    BedGraph: SPAN | {"value": 2.0},
    NarrowPeak: BED6 | SIGNAL | {"peak": 2},
    BroadPeak: BED6 | SIGNAL,
    GappedPeak: BED12 | SIGNAL,
    BedPE: {
        "refname1": "chr1",
        "start1": 1,
        "end1": 10,
        "refname2": "chr2",
        "start2": 3,
        "end2": 4,
        "name": "a",
        "score": 5,
        "strand1": BedStrand.Positive,
        "strand2": BedStrand.Negative,
    },
}
"""The fields of a valid record of every concrete BED class bedspec ships."""

KINDS: dict[str, str] = {
    "refname": "text",
    "refname1": "text",
    "refname2": "text",
    "start": "int",
    "end": "int",
    "start1": "int",
    "end1": "int",
    "start2": "int",
    "end2": "int",
    "peak": "int",
    "name": "optional text",
    "score": "optional int",
    "thick_start": "optional int",
    "thick_end": "optional int",
    "block_count": "optional int",
    "strand": "strand",
    "strand1": "strand",
    "strand2": "strand",
    "item_rgb": "color",
    "block_sizes": "ints",
    "block_starts": "ints",
    "extra": "texts",
    "signal_value": "float",
    "p_value": "float",
    "q_value": "float",
    "value": "float",
}
"""The kind of value each field of a BED class holds."""

EXPECTED: dict[str, str] = {
    "text": "a str",
    "optional text": "a str or None",
    "int": "an int",
    "optional int": "an int or None",
    "float": "a float",
    "strand": "a BedStrand, '+', '-', '.' or None",
    "color": "a BedColor, 'r,g,b', '0' or None",
    "ints": "a tuple of int or None",
    "texts": "a tuple of str",
}
"""How the error for a value of the wrong type describes the values each kind of field takes."""

REFUSED: dict[str, list[tuple[object, type[Exception]]]] = {
    "text": [(1, TypeError), (None, TypeError), (b"chr1", TypeError)],
    "optional text": [(1, TypeError), (b"a", TypeError)],
    "int": [(True, TypeError), ("1", TypeError), (1.0, TypeError), (None, TypeError)],
    "optional int": [(False, TypeError), ("1", TypeError), (1.0, TypeError)],
    "float": [(True, TypeError), ("2.0", TypeError), (None, TypeError)],
    "strand": [(1, TypeError), (True, TypeError), ("x", ValueError), ("plus", ValueError)],
    "color": [((255, 0, 0), TypeError), ("red", ValueError), ("256,0,0", ValueError)],
    "ints": [("2,3", TypeError), ((2.0, 3), TypeError), ((True, 3), TypeError)],
    "texts": [("x", TypeError), ((1,), TypeError), (None, TypeError)],
}
"""Values of the wrong type for each kind of field, and the error each raises."""


def build(bed_type: type[BedLike], **changes: Any) -> Any:
    """Build a valid record of a BED class, with any fields changed."""
    return bed_type(**(VALID[bed_type] | changes))


def types_of(record: BedLike) -> list[object]:
    """Return the type of each field of a record, or of each value of a tuple field."""
    types: list[object] = []
    for field in fields(record):
        value: object = getattr(record, field.name)
        if isinstance(value, tuple):
            types.append([type(item) for item in cast("tuple[object, ...]", value)])
        else:
            types.append(type(value))
    return types


def refused_cases() -> list[Any]:
    """Return a case for every field of every BED class and every value of the wrong type."""
    return [
        pytest.param(
            bed_type,
            name,
            value,
            error,
            id=f"{bed_type.__name__}-{name}-{value!r}",
        )
        for bed_type, values in VALID.items()
        for name in values
        for value, error in REFUSED[KINDS[name]]
    ]


def test_every_concrete_bed_class_is_checked() -> None:
    """Test that a valid record is defined for every BED class bedspec ships but its bases."""
    shipped = {
        value
        for name in bedspec.__all__
        if isinstance(value := getattr(bedspec, name), type)
        and issubclass(value, BedLike)
        and value not in {BedLike, PointBed, SimpleBed, PairBed}
    }
    assert shipped == set(VALID)


@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_valid_records_keep_their_values(bed_type: type[BedLike]) -> None:
    """Test that a record of values of the declared types keeps each value as it is given."""
    record = build(bed_type)
    for name, value in VALID[bed_type].items():
        assert getattr(record, name) is value


@pytest.mark.parametrize("bed_type,name,value,error", refused_cases())
def test_values_of_the_wrong_type_are_refused(
    bed_type: type[BedLike],
    name: str,
    value: object,
    error: type[Exception],
) -> None:
    """Test that a value of the wrong type is refused with the field, its type and the value."""
    message = f"{name} must be {EXPECTED[KINDS[name]]}, not {type(value).__name__} {value!r}!"
    with pytest.raises(error, match=f"^{re.escape(message)}$"):
        _ = build(bed_type, **{name: value})


@pytest.mark.parametrize(
    "text,strand",
    [("+", BedStrand.Positive), ("-", BedStrand.Negative), (".", None)],
)
@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_strand_text_is_read_as_a_strand(
    bed_type: type[BedLike],
    text: str,
    strand: BedStrand | None,
) -> None:
    """Test that the BED text of a strand is converted into the strand, or None for `.`."""
    for name in VALID[bed_type]:
        if KINDS[name] == "strand":
            assert getattr(build(bed_type, **{name: text}), name) is strand


def test_a_strand_given_as_text_is_the_strand_enum() -> None:
    """Test that a strand given as `+` is the strand itself, and not text equal to it."""
    record = Bed6(refname="chr1", start=1, end=2, name="a", score=0, strand="+")  # type: ignore[arg-type]  # pyright: ignore[reportArgumentType]
    assert record.strand is BedStrand.Positive
    assert record.strand.name == "Positive"
    assert record == Bed6(
        refname="chr1",
        start=1,
        end=2,
        name="a",
        score=0,
        strand=BedStrand.Positive,
    )


@pytest.mark.parametrize(
    "text,color",
    [("255,0,0", BedColor(255, 0, 0)), ("0,128,255", BedColor(0, 128, 255)), ("0", None)],
)
@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_color_text_is_read_as_a_color(
    bed_type: type[BedLike],
    text: str,
    color: BedColor | None,
) -> None:
    """Test that the BED text of a color is converted into the color, or None for `0`."""
    if "item_rgb" in VALID[bed_type]:
        assert build(bed_type, item_rgb=text).item_rgb == color


@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_lists_are_converted_into_tuples(bed_type: type[BedLike]) -> None:
    """Test that a list of block sizes, block starts or extra columns is converted to a tuple."""
    lists = {
        name: list(value)
        for name, value in VALID[bed_type].items()
        if KINDS[name] in {"ints", "texts"}
    }
    record = build(bed_type, **lists)
    assert record == build(bed_type)
    assert hash(record) == hash(build(bed_type))
    for name in lists:
        assert type(getattr(record, name)) is tuple


@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_ints_are_converted_into_floats(bed_type: type[BedLike]) -> None:
    """Test that an int given for a float field is converted into a float."""
    ints = {name: int(value) for name, value in VALID[bed_type].items() if KINDS[name] == "float"}
    record = build(bed_type, **ints)
    assert record == build(bed_type)
    for name in ints:
        assert type(getattr(record, name)) is float


@pytest.mark.parametrize("bed_type", VALID, ids=lambda bed_type: bed_type.__name__)
def test_numpy_numbers_are_converted_into_python_numbers(bed_type: type[BedLike]) -> None:
    """Test that numpy integers and floats are converted into ints and floats."""
    numpy = pytest.importorskip("numpy")
    numbers: dict[str, Any] = {}
    for name, value in VALID[bed_type].items():
        if KINDS[name] in {"int", "optional int"}:
            numbers[name] = numpy.int64(value)
        elif KINDS[name] == "float":
            numbers[name] = numpy.float32(value)
        elif KINDS[name] == "ints":
            numbers[name] = tuple(numpy.uint32(number) for number in value)
    record = build(bed_type, **numbers)
    assert record == build(bed_type)
    assert hash(record) == hash(build(bed_type))
    assert types_of(record) == types_of(build(bed_type))


def test_numpy_floats_are_refused_for_int_fields() -> None:
    """Test that a numpy float is refused where an int is expected."""
    numpy = pytest.importorskip("numpy")
    with pytest.raises(
        TypeError, match=r"^start must be an int, not float64 np\.float64\(1\.0\)!$"
    ):
        _ = Bed3(refname="chr1", start=numpy.float64(1.0), end=2)


def test_numpy_bools_are_refused_for_int_fields() -> None:
    """Test that a numpy bool is refused where an int is expected."""
    numpy = pytest.importorskip("numpy")
    with pytest.raises(TypeError, match="^score must be an int or None"):
        _ = build(Bed5, score=numpy.True_)


def test_text_subclasses_are_kept() -> None:
    """Test that an instance of a subclass of str is kept as it is given."""

    class Refname(str):
        """A reference sequence name."""

    refname = Refname("chr1")
    assert Bed3(refname=refname, start=1, end=2).refname is refname


def test_an_invalid_color_text_explains_why() -> None:
    """Test that color text with a value out of range raises with the reason as its cause."""
    with pytest.raises(ValueError, match="^item_rgb must be") as error:
        _ = build(Bed9, item_rgb="256,0,0")
    assert "RGB color values must be in the range [0, 255]" in str(error.value.__cause__)


def test_converted_values_are_still_checked() -> None:
    """Test that a converted value is checked like any other value of its field."""
    numpy = pytest.importorskip("numpy")
    with pytest.raises(ValueError, match="score must be between 0 and 1000!"):
        _ = build(Bed6, score=numpy.int64(1001))
    with pytest.raises(ValueError, match="Blocks must be in ascending order"):
        _ = build(Bed12, block_sizes=[2, 3], block_starts=[0, 1])


def test_replace_checks_the_types_of_the_copy() -> None:
    """Test that a changed copy of a record is converted and checked like any other record."""
    record = build(Bed6)
    assert replace(record, strand="-").strand is BedStrand.Negative
    with pytest.raises(TypeError, match="^end must be an int, not str '9'!$"):
        _ = replace(record, end="9")


@pytest.mark.parametrize("value", [True, "1", 1.5, None])
def test_colors_refuse_values_that_are_not_ints(value: object) -> None:
    """Test that a color refuses a red, green or blue value that is not an int."""
    with pytest.raises(TypeError, match=f"^g must be an int, not {type(value).__name__} "):
        _ = BedColor(0, value, 0)  # type: ignore[arg-type]  # pyright: ignore[reportArgumentType]


def test_colors_convert_numpy_integers() -> None:
    """Test that a color converts numpy integers into ints."""
    numpy = pytest.importorskip("numpy")
    color = BedColor(numpy.uint8(255), numpy.int64(0), 0)
    assert color == BedColor(255, 0, 0)
    assert all(type(value) is int for value in (color.r, color.g, color.b))


def test_records_read_from_text_hold_values_of_their_declared_types() -> None:
    """Test that a record read from BED text holds values of exactly its declared types."""
    line = "chr1\t1\t10\ta\t5\t+\t1\t10\t255,0,0\t2\t2,3\t0,6\textra\n"
    with BedReader[Bed12N](StringIO(line)) as reader:
        (record,) = list(reader)
    assert record == build(Bed12N, extra=("extra",))
    assert types_of(record) == types_of(build(Bed12N))
