import dataclasses
from abc import ABC
from abc import abstractmethod
from array import array
from bisect import bisect_right
from collections.abc import Callable
from collections.abc import Iterable
from collections.abc import Iterator
from contextlib import AbstractContextManager
from dataclasses import Field
from dataclasses import dataclass
from dataclasses import field
from enum import Enum
from enum import unique
from itertools import accumulate
from itertools import chain
from numbers import Real
from operator import index
from types import NoneType
from types import TracebackType
from typing import Any
from typing import ClassVar
from typing import Protocol
from typing import TypeAlias
from typing import TypeVar
from typing import cast
from typing import final
from typing import runtime_checkable

from typeline import ExtraColumns
from typing_extensions import Self
from typing_extensions import TypeAliasType
from typing_extensions import is_protocol
from typing_extensions import override

COMMENT_PREFIXES: set[str] = {"#", "browser", "track"}
"""The set of BED comment prefixes that this library supports."""

MISSING_FIELD: str = "."
"""The string used to indicate a missing field in a BED record."""


def _plain_refname(refname: str) -> bool:
    """Whether a reference name can be written unquoted in a region string."""
    return _quotable(refname) and not refname.startswith("{")


def _quotable(refname: str) -> bool:
    """Whether a reference name is free of whitespace and control characters."""
    return refname != "" and refname.isprintable() and not any(char.isspace() for char in refname)


def _position(text: str) -> int | None:
    """A 1-based position of up to 18 digits, plain or with commas as thousands separators."""
    head, *groups = text.split(",")
    digits = head + "".join(groups)
    if not (digits.isascii() and digits.isdigit()) or len(digits) > 18:
        return None
    if groups and (len(head) > 3 or any(len(group) != 3 for group in groups)):
        return None
    return int(digits)


def _region(refname: str, start: int, end: int) -> str:
    """Format a 0-based half-open span as a 1-based closed region string."""
    if not _plain_refname(refname):
        raise ValueError(
            f"Cannot format reference name {refname!r} as a region. It must not start with '{{'"
            + " or hold whitespace or control characters!"
        )
    if end <= start:
        raise ValueError(
            "Cannot format a zero-length record as a region, since a 1-based closed region holds"
            + f" at least one base. Found refname '{refname}' with start and end {start}!"
        )
    return f"{refname}:{start + 1}-{end}"


def _check_span(refname: str, start: int, end: int, suffix: str = "") -> None:
    """Check that a span is named, starts at or after 0, and ends at or after its start."""
    if not refname:
        raise ValueError(f"refname{suffix} must not be empty!")
    if start < 0:
        raise ValueError(f"start{suffix} must be greater than or equal to 0!")
    if end < start:
        raise ValueError(f"end{suffix} must be greater than or equal to start{suffix}!")


def _check_name(name: str | None) -> None:
    """Check that a name, if given, is 1 to 255 characters long."""
    if name is not None and not 1 <= len(name) <= 255:
        raise ValueError("name must be 1 to 255 characters long!")


def _check_thick(start: int, end: int, thick_start: int | None, thick_end: int | None) -> None:
    """Check that a thick part is given whole or not at all, and sits within its feature."""
    if (thick_start is None) != (thick_end is None):
        raise ValueError("thick_start and thick_end must both be None or both be set!")
    if thick_start is not None and thick_end is not None:
        if not start <= thick_start <= thick_end <= end:
            raise ValueError(
                "thick_start and thick_end must satisfy start <= thick_start <= thick_end <= end!"
            )


def _thick_territory(
    record: "BedLike", refname: str, thick_start: int | None, thick_end: int | None
) -> "Territory":
    """Return the bases of a record's spans from its thick start to its thick end."""
    if thick_start is None or thick_end is None:
        return Territory()
    return record.territory() & Territory([Bed3(refname, start=thick_start, end=thick_end)])


def _check_score(score: int | None) -> None:
    """Check that a score, if given, is between 0 and 1000."""
    if score is not None and not 0 <= score <= 1000:
        raise ValueError("score must be between 0 and 1000!")


_Kind: TypeAlias = tuple[str, Callable[[Any], Any]]
"""A description of a field's type, and a function converting a value into it or raising."""


def _convert_fields(record: object, **kinds: _Kind) -> None:
    """Convert each given field of a record into its type, or raise with the field and value.

    Raises:
        TypeError: If a field holds a value of another type that cannot stand for its type.
        ValueError: If a field holds text that is not the BED text of a value of its type.
    """
    for name, (expected, convert) in kinds.items():
        value = getattr(record, name)
        try:
            converted = convert(value)
        except (TypeError, ValueError) as error:
            raise type(error)(
                f"{name} must be {expected}, not {type(value).__name__} {value!r}!"
            ) from error
        if converted is not value:
            object.__setattr__(record, name, converted)


def _optional(convert: Callable[[Any], Any]) -> Callable[[Any], Any]:
    """Return a conversion that also allows None."""
    return lambda value: None if value is None else convert(value)


def _as_text(value: Any) -> str:
    """Return text as it is, refusing anything else."""
    if not isinstance(value, str):
        raise TypeError
    return value


def _as_int(value: Any) -> int:
    """Return an integer, like a numpy integer, as an int, refusing a bool, text, or a float."""
    if isinstance(value, bool):
        raise TypeError
    return index(value)


def _as_float(value: Any) -> float:
    """Return a real number, like an int or a numpy float, as a float, refusing a bool or text."""
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError
    return float(value)


def _as_ints(value: Any) -> tuple[int, ...]:
    """Return a tuple or list of integers as a tuple of ints."""
    if not isinstance(value, tuple | list):
        raise TypeError
    return tuple(map(_as_int, cast("Iterable[Any]", value)))


def _as_texts(value: Any) -> tuple[str, ...]:
    """Return a tuple or list of text as a tuple of text."""
    if not isinstance(value, tuple | list):
        raise TypeError
    return tuple(map(_as_text, cast("Iterable[Any]", value)))


_STR_OR_NONE: frozenset[type] = frozenset({str, NoneType})
_INT_OR_NONE: frozenset[type] = frozenset({int, NoneType})

_TEXT: _Kind = ("a str", _as_text)
_MAYBE_TEXT: _Kind = ("a str or None", _optional(_as_text))
_INT: _Kind = ("an int", _as_int)
_MAYBE_INT: _Kind = ("an int or None", _optional(_as_int))
_FLOAT: _Kind = ("a float", _as_float)
_MAYBE_INTS: _Kind = ("a tuple of int or None", _optional(_as_ints))
_TEXTS: _Kind = ("a tuple of str", _as_texts)


@runtime_checkable
class DataclassInstance(Protocol):
    """A protocol for objects that are dataclass instances."""

    __dataclass_fields__: ClassVar[dict[str, Field[Any]]]


@unique
class BedStrand(str, Enum):
    """BED strands for forward and reverse orientations."""

    Positive = "+"
    """The positive BED strand."""

    Negative = "-"
    """The negative BED strand."""

    def opposite(self) -> "BedStrand":
        """Return the opposite BED strand."""
        if self is BedStrand.Positive:
            return BedStrand.Negative
        else:
            return BedStrand.Positive

    @override
    def __str__(self) -> str:
        """Return this strand as a string."""
        return self.value


@runtime_checkable
class ReferenceSpan(Protocol):
    """A structural protocol for 0-based half-open objects located on a reference sequence."""

    refname: str
    start: int
    end: int


@runtime_checkable
class Named(Protocol):
    """A structural protocol for a named BED type."""

    name: str | None


@runtime_checkable
class Stranded(Protocol):
    """A structural protocol for stranded BED types."""

    strand: BedStrand | None


class BedLike(ABC):
    """An abstract base class for all types of BED records."""

    __dataclass_fields__: ClassVar[dict[str, Field[Any]]]

    def __init_subclass__(cls) -> None:
        if "territory" in vars(cls):
            raise TypeError(
                "Override spans() in custom BED class definitions, not territory(), which is built"
                + " from spans()!"
            )
        return super().__init_subclass__()

    @abstractmethod
    def spans(self) -> Iterator[ReferenceSpan]:
        """Yield the pieces of this BED record on reference sequences, each with its strand."""

    @final
    def territory(self) -> "Territory":
        """Return the bases the spans of this BED record hold, without their strands."""
        return Territory(self.spans())


BedType = TypeVar("BedType", bound=BedLike)
"""A type variable for any kind of BED record type."""


@dataclass(frozen=True)
class PointBed(BedLike, ABC):
    """An abstract class for a BED record that describes a 0-based 1-length point."""

    refname: str
    start: int

    def __init_subclass__(cls) -> None:
        if not dataclasses.is_dataclass(cls):
            raise TypeError(
                "You must annotate custom BED class definitions with @dataclass(frozen=True)!"
            )
        return super().__init_subclass__()

    def __post_init__(self) -> None:
        """Validate this point BED record."""
        if not (type(self.refname) is str and type(self.start) is int):
            _convert_fields(self, refname=_TEXT, start=_INT)
        if not self.refname:
            raise ValueError("refname must not be empty!")
        if self.start < 0:
            raise ValueError("start must be greater than or equal to 0!")

    @final
    def __len__(self) -> int:
        """The length of this record."""
        return 1

    @final
    def to_region(self) -> str:
        """Return this point as a 1-based closed region string, like `chr1:1001-1001`.

        Both ends are written, since samtools reads `chr1:1001` as the rest of the reference.

        Raises:
            ValueError: If the reference name starts with `{` or holds whitespace or control
                characters.
        """
        return _region(self.refname, self.start, self.start + 1)

    @override
    def spans(self) -> Iterator[ReferenceSpan]:
        """Yield the one 1-length span of this point BED record."""
        yield Bed3(refname=self.refname, start=self.start, end=self.start + 1)


@dataclass(frozen=True)
class SimpleBed(BedLike, ReferenceSpan, ABC):
    """An abstract class for a BED record that describes a contiguous linear interval."""

    refname: str
    start: int
    end: int

    def __init_subclass__(cls) -> None:
        if not dataclasses.is_dataclass(cls):
            raise TypeError(
                "You must annotate custom BED class definitions with @dataclass(frozen=True)!"
            )
        return super().__init_subclass__()

    def __post_init__(self) -> None:
        """Validate this linear BED record."""
        if not (type(self.refname) is str and type(self.start) is int and type(self.end) is int):
            _convert_fields(self, refname=_TEXT, start=_INT, end=_INT)
        _check_span(self.refname, self.start, self.end)

    @final
    def __len__(self) -> int:
        """The length of this record."""
        return self.end - self.start

    @final
    def to_region(self) -> str:
        """Return this record as a 1-based closed region string, like `chr1:1001-2000`.

        Strand is not written.

        Raises:
            ValueError: If the record is zero-length, which htslib would read as the whole
                reference or reject, or if the reference name starts with `{` or holds whitespace
                or control characters.
        """
        return _region(self.refname, self.start, self.end)

    @override
    def spans(self) -> Iterator[ReferenceSpan]:
        """Yield the one span of a linear BED record, which is itself."""
        yield self


@dataclass(frozen=True)
class PairBed(BedLike, ABC):
    """An abstract base class for a BED record that describes a pair of linear linear intervals."""

    refname1: str
    start1: int
    end1: int
    refname2: str
    start2: int
    end2: int

    def __init_subclass__(cls) -> None:
        if not dataclasses.is_dataclass(cls):
            raise TypeError(
                "You must annotate custom BED class definitions with @dataclass(frozen=True)!"
            )
        return super().__init_subclass__()

    def __post_init__(self) -> None:
        """Validate this pair of BED records."""
        if not (
            type(self.refname1) is str
            and type(self.start1) is int
            and type(self.end1) is int
            and type(self.refname2) is str
            and type(self.start2) is int
            and type(self.end2) is int
        ):
            _convert_fields(
                self,
                refname1=_TEXT,
                start1=_INT,
                end1=_INT,
                refname2=_TEXT,
                start2=_INT,
                end2=_INT,
            )
        _check_span(self.refname1, self.start1, self.end1, suffix="1")
        _check_span(self.refname2, self.start2, self.end2, suffix="2")

    @property
    def bed1(self) -> SimpleBed:
        """The first of the two intervals."""
        return Bed3(refname=self.refname1, start=self.start1, end=self.end1)

    @property
    def bed2(self) -> SimpleBed:
        """The second of the two intervals."""
        return Bed3(refname=self.refname2, start=self.start2, end=self.end2)

    @override
    def spans(self) -> Iterator[ReferenceSpan]:
        """Yield the two intervals of this BED record, each with its own strand."""
        yield self.bed1
        yield self.bed2


@dataclass(slots=True, frozen=True)
class BedColor:
    """The color of a BED record in red, green, and blue color values."""

    r: int
    g: int
    b: int

    def __post_init__(self) -> None:
        """Validate that all color values are well-formatted."""
        if not (type(self.r) is int and type(self.g) is int and type(self.b) is int):
            _convert_fields(self, r=_INT, g=_INT, b=_INT)
        if any(value > 255 or value < 0 for value in (self.r, self.g, self.b)):
            raise ValueError(f"RGB color values must be in the range [0, 255] but found: {self}")

    @classmethod
    def from_string(cls, string: str) -> Self:
        """Build a BED color instance from a string."""
        try:
            r, g, b = map(int, string.split(","))
        except ValueError as error:
            raise ValueError(f"Invalid string '{string}'. Expected 'int,int,int'!") from error
        return cls(r, g, b)

    @override
    def __str__(self) -> str:
        """Return a comma-delimited string representation of this BED color."""
        return f"{self.r},{self.g},{self.b}"


_STRANDS: dict[str, BedStrand | None] = {
    BedStrand.Positive.value: BedStrand.Positive,
    BedStrand.Negative.value: BedStrand.Negative,
    MISSING_FIELD: None,
}
"""The strand, or None, that the BED text of each strand stands for."""


def _as_strand(value: Any) -> BedStrand | None:
    """Return a strand, or None, given as itself or as its BED text: `+`, `-` or `.`."""
    if value is None or isinstance(value, BedStrand):
        return value
    if not isinstance(value, str):
        raise TypeError
    if value not in _STRANDS:
        raise ValueError
    return _STRANDS[value]


def _as_color(value: Any) -> BedColor | None:
    """Return a color, or None, given as itself or as its BED text: `r,g,b` or `0`."""
    if value is None or isinstance(value, BedColor):
        return value
    if not isinstance(value, str):
        raise TypeError
    return None if value == "0" else BedColor.from_string(value)


_STRAND_OR_NONE: frozenset[type] = frozenset({BedStrand, NoneType})
_COLOR_OR_NONE: frozenset[type] = frozenset({BedColor, NoneType})

_STRAND: _Kind = ("a BedStrand, '+', '-', '.' or None", _as_strand)
_COLOR: _Kind = ("a BedColor, 'r,g,b', '0' or None", _as_color)


def _is_tuple_of_int(values: tuple[int, ...]) -> bool:
    """Return whether a value is a tuple of ints, with no int subclass like bool among them."""
    return type(values) is tuple and not [value for value in values if type(value) is not int]


def _convert_thick_and_color(record: "Bed9 | Bed12") -> None:
    """Convert the fields a BED9 or BED12 record has from name to color into their types."""
    if not (
        type(record.name) in _STR_OR_NONE
        and type(record.score) in _INT_OR_NONE
        and type(record.strand) in _STRAND_OR_NONE
        and type(record.thick_start) in _INT_OR_NONE
        and type(record.thick_end) in _INT_OR_NONE
        and type(record.item_rgb) in _COLOR_OR_NONE
    ):
        _convert_fields(
            record,
            name=_MAYBE_TEXT,
            score=_MAYBE_INT,
            strand=_STRAND,
            thick_start=_MAYBE_INT,
            thick_end=_MAYBE_INT,
            item_rgb=_COLOR,
        )


def _convert_extra(record: "Bed3N | Bed4N | Bed5N | Bed6N | Bed9N | Bed12N") -> None:
    """Convert the extra columns of a BED+N record into a tuple of text."""
    extra = record.extra
    if not (type(extra) is tuple and not [value for value in extra if type(value) is not str]):
        _convert_fields(record, extra=_TEXTS)


@dataclass(slots=True, frozen=True)
class Bed2(PointBed):
    """A BED2 record that describes a single 0-based 1-length point."""

    refname: str
    start: int


@dataclass(slots=True, frozen=True)
class Bed3(SimpleBed):
    """A BED3 record that describes a contiguous linear interval."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)

    @classmethod
    def from_region(cls, region: str, /, **fields: Any) -> Self:
        """Build a record from a 1-based closed region string, like `chr1:1,001-2,000`.

        The reference name is everything before the last colon, or a brace-quoted name, like
        `{chr1:1}` in `{chr1:1}:1-2`, as htslib reads it, and must not hold whitespace or control
        characters. Both ends are required, each up to 18 ASCII digits, written plain or with
        commas as thousands separators. Any other fields of the record are given as keywords, which
        may include one called `region`.

        Raises:
            ValueError: If the string is not `refname:start-end`, the start is less than 1, or the
                end is before the start.
        """
        refname, _, span = region.rpartition(":")
        first, _, last = span.partition("-")
        if refname.startswith("{") and refname.endswith("}") and "}" not in refname[1:-1]:
            refname = refname[1:-1] if _quotable(refname[1:-1]) else ""
        elif not _plain_refname(refname):
            refname = ""
        start, end = _position(first), _position(last)
        if not refname or start is None or end is None:
            raise ValueError(f"Invalid region '{region}'. Expected 'refname:start-end'!")
        if start < 1:
            raise ValueError(f"Invalid region '{region}'. The 1-based start must be at least 1!")
        if end < start:
            raise ValueError(f"Invalid region '{region}'. The end must not be before the start!")
        return cls(refname, start=start - 1, end=end, **fields)


@dataclass(slots=True, frozen=True)
class Bed4(SimpleBed):
    """A BED4 record that describes a contiguous linear interval."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    name: str | None = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED4 record."""
        super(Bed4, self).__post_init__()
        if type(self.name) not in _STR_OR_NONE:
            _convert_fields(self, name=_MAYBE_TEXT)
        _check_name(self.name)


@dataclass(slots=True, frozen=True)
class Bed5(SimpleBed, Named):
    """A BED5 record that describes a contiguous linear interval."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    name: str | None = field(kw_only=True)
    score: int | None = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED5 record."""
        super(Bed5, self).__post_init__()
        if not (type(self.name) in _STR_OR_NONE and type(self.score) in _INT_OR_NONE):
            _convert_fields(self, name=_MAYBE_TEXT, score=_MAYBE_INT)
        _check_name(self.name)
        _check_score(self.score)


@dataclass(slots=True, frozen=True)
class Bed6(SimpleBed, Named, Stranded):
    """A BED6 record that describes a contiguous linear interval."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    name: str | None = field(kw_only=True)
    score: int | None = field(kw_only=True)
    strand: BedStrand | None = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED6 record."""
        super(Bed6, self).__post_init__()
        if not (
            type(self.name) in _STR_OR_NONE
            and type(self.score) in _INT_OR_NONE
            and type(self.strand) in _STRAND_OR_NONE
        ):
            _convert_fields(self, name=_MAYBE_TEXT, score=_MAYBE_INT, strand=_STRAND)
        _check_name(self.name)
        _check_score(self.score)


@dataclass(slots=True, frozen=True)
class Bed9(SimpleBed, Named, Stranded):
    """A BED9 record that describes a contiguous linear interval with a thick part and a color."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    name: str | None = field(kw_only=True)
    score: int | None = field(kw_only=True)
    strand: BedStrand | None = field(kw_only=True)
    thick_start: int | None = field(kw_only=True)
    thick_end: int | None = field(kw_only=True)
    item_rgb: BedColor | None = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED9 record."""
        super(Bed9, self).__post_init__()
        _convert_thick_and_color(self)
        _check_name(self.name)
        _check_score(self.score)
        _check_thick(self.start, self.end, self.thick_start, self.thick_end)

    def thick_territory(self) -> "Territory":
        """Return the bases of this record in its thick part, none if the thick part is unset."""
        return _thick_territory(self, self.refname, self.thick_start, self.thick_end)


@dataclass(slots=True, frozen=True)
class Bed12(SimpleBed, Named, Stranded):
    """A BED12 record that describes a contiguous linear interval."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    name: str | None = field(kw_only=True)
    score: int | None = field(kw_only=True)
    strand: BedStrand | None = field(kw_only=True)
    thick_start: int | None = field(kw_only=True)
    thick_end: int | None = field(kw_only=True)
    item_rgb: BedColor | None = field(kw_only=True)
    block_count: int | None = field(kw_only=True)
    block_sizes: tuple[int, ...] | None = field(kw_only=True)
    block_starts: tuple[int, ...] | None = field(kw_only=True)

    def __post_init__(self) -> None:
        """Validate this BED12 record."""
        super(Bed12, self).__post_init__()
        _convert_thick_and_color(self)
        count, sizes, starts = self.block_count, self.block_sizes, self.block_starts
        if not (
            type(count) in _INT_OR_NONE
            and (sizes is None or _is_tuple_of_int(sizes))
            and (starts is None or _is_tuple_of_int(starts))
        ):
            _convert_fields(
                self,
                block_count=_MAYBE_INT,
                block_sizes=_MAYBE_INTS,
                block_starts=_MAYBE_INTS,
            )
            count, sizes, starts = self.block_count, self.block_sizes, self.block_starts
        _check_name(self.name)
        _check_score(self.score)
        _check_thick(self.start, self.end, self.thick_start, self.thick_end)
        if count is None:
            if sizes is not None or starts is not None:
                raise ValueError("block_count, block_sizes, block_starts must all be set or unset!")
        else:
            if sizes is None or starts is None:
                raise ValueError("block_count, block_sizes, block_starts must all be set or unset!")
            if count <= 0:
                raise ValueError("When set, block_count must be greater than or equal to 1!")
            if count != len(sizes) or count != len(starts):
                raise ValueError("Length of block_sizes and block_starts must equal block_count!")
            if starts[0] != 0:
                raise ValueError("block_starts must start with 0!")
            if min(sizes) <= 0:
                raise ValueError("All sizes in block_size must be greater than or equal to one!")
            if any([
                start < previous + size
                for previous, size, start in zip(starts, sizes, starts[1:], strict=False)
            ]):
                raise ValueError("Blocks must be in ascending order and must not overlap!")
            if (self.start + starts[-1] + sizes[-1]) != self.end:
                raise ValueError("The last defined block's end must be equal to the BED end!")

    def thick_territory(self) -> "Territory":
        """Return the bases of this record's blocks in its thick part, none if it is unset."""
        return _thick_territory(self, self.refname, self.thick_start, self.thick_end)

    @override
    def spans(self) -> Iterator[ReferenceSpan]:
        """Yield each block of this record on its strand, or the record if it has no blocks."""
        if self.block_starts is None or self.block_sizes is None:
            yield self
            return
        for block_start, block_size in zip(self.block_starts, self.block_sizes, strict=True):
            start = self.start + block_start
            yield Bed6(
                refname=self.refname,
                start=start,
                end=start + block_size,
                name=self.name,
                score=self.score,
                strand=self.strand,
            )


@dataclass(slots=True, frozen=True)
class Bed3N(Bed3):
    """A BED3+N record: a BED3 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED3+N record."""
        super(Bed3N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class Bed4N(Bed4):
    """A BED4+N record: a BED4 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED4+N record."""
        super(Bed4N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class Bed5N(Bed5):
    """A BED5+N record: a BED5 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED5+N record."""
        super(Bed5N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class Bed6N(Bed6):
    """A BED6+N record: a BED6 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED6+N record."""
        super(Bed6N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class Bed9N(Bed9):
    """A BED9+N record: a BED9 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED9+N record."""
        super(Bed9N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class Bed12N(Bed12):
    """A BED12+N record: a BED12 record followed by any number of extra columns, kept as text."""

    extra: ExtraColumns = field(default=(), kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BED12+N record."""
        super(Bed12N, self).__post_init__()
        _convert_extra(self)


@dataclass(slots=True, frozen=True)
class NarrowPeak(Bed6):
    """An ENCODE narrowPeak (BED6+4) record of a peak with a summit.

    ENCODE writes -1 for a p-value, q-value, or summit that is not given.
    """

    signal_value: float = field(kw_only=True)
    """The overall enrichment of the peak."""

    p_value: float = field(kw_only=True)
    """The -log10 p-value of the peak, or -1."""

    q_value: float = field(kw_only=True)
    """The -log10 q-value of the peak, or -1."""

    peak: int = field(kw_only=True)
    """The summit, as a 0-based offset from start, or -1."""

    @override
    def __post_init__(self) -> None:
        """Validate this narrowPeak record."""
        super(NarrowPeak, self).__post_init__()
        if not (
            type(self.signal_value) is float
            and type(self.p_value) is float
            and type(self.q_value) is float
            and type(self.peak) is int
        ):
            _convert_fields(self, signal_value=_FLOAT, p_value=_FLOAT, q_value=_FLOAT, peak=_INT)
        if self.peak != -1 and not 0 <= self.peak < self.end - self.start:
            raise ValueError("peak must be -1 or an offset within the feature!")


@dataclass(slots=True, frozen=True)
class BroadPeak(Bed6):
    """An ENCODE broadPeak (BED6+3) record of a broad region of enrichment.

    ENCODE writes -1 for a p-value or q-value that is not given.
    """

    signal_value: float = field(kw_only=True)
    """The overall enrichment of the region."""

    p_value: float = field(kw_only=True)
    """The -log10 p-value of the region, or -1."""

    q_value: float = field(kw_only=True)
    """The -log10 q-value of the region, or -1."""

    @override
    def __post_init__(self) -> None:
        """Validate this broadPeak record."""
        super(BroadPeak, self).__post_init__()
        if not (
            type(self.signal_value) is float
            and type(self.p_value) is float
            and type(self.q_value) is float
        ):
            _convert_fields(self, signal_value=_FLOAT, p_value=_FLOAT, q_value=_FLOAT)


@dataclass(slots=True, frozen=True)
class GappedPeak(Bed12):
    """An ENCODE gappedPeak (BED12+3) record of a peak made of blocks.

    ENCODE writes -1 for a p-value or q-value that is not given.
    """

    signal_value: float = field(kw_only=True)
    """The overall enrichment of the peak."""

    p_value: float = field(kw_only=True)
    """The -log10 p-value of the peak, or -1."""

    q_value: float = field(kw_only=True)
    """The -log10 q-value of the peak, or -1."""

    @override
    def __post_init__(self) -> None:
        """Validate this gappedPeak record."""
        super(GappedPeak, self).__post_init__()
        if not (
            type(self.signal_value) is float
            and type(self.p_value) is float
            and type(self.q_value) is float
        ):
            _convert_fields(self, signal_value=_FLOAT, p_value=_FLOAT, q_value=_FLOAT)


@dataclass(slots=True, frozen=True)
class BedGraph(SimpleBed):
    """A bedGraph feature for continuous-valued data."""

    refname: str
    start: int = field(kw_only=True)
    end: int = field(kw_only=True)
    value: float = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this bedGraph record."""
        super(BedGraph, self).__post_init__()
        if type(self.value) is not float:
            _convert_fields(self, value=_FLOAT)


@dataclass(slots=True, frozen=True)
class BedPE(PairBed, Named):
    """A BED record that describes a pair of BED records as per the bedtools spec."""

    refname1: str = field(kw_only=True)
    start1: int = field(kw_only=True)
    end1: int = field(kw_only=True)
    refname2: str = field(kw_only=True)
    start2: int = field(kw_only=True)
    end2: int = field(kw_only=True)
    name: str | None = field(kw_only=True)
    score: int | None = field(kw_only=True)
    strand1: BedStrand | None = field(kw_only=True)
    strand2: BedStrand | None = field(kw_only=True)

    @override
    def __post_init__(self) -> None:
        """Validate this BEDPE record."""
        super(BedPE, self).__post_init__()
        if not (
            type(self.name) in _STR_OR_NONE
            and type(self.score) in _INT_OR_NONE
            and type(self.strand1) in _STRAND_OR_NONE
            and type(self.strand2) in _STRAND_OR_NONE
        ):
            _convert_fields(
                self,
                name=_MAYBE_TEXT,
                score=_MAYBE_INT,
                strand1=_STRAND,
                strand2=_STRAND,
            )

    @property
    def _bed_score(self) -> int | None:
        """This pair's score if BED can hold it, since a BEDPE score is not limited to 0-1000."""
        return self.score if self.score is None or 0 <= self.score <= 1000 else None

    @property
    @override
    def bed1(self) -> Bed6:
        """The first of the two intervals as a BED6 record, without a score BED can't hold."""
        return Bed6(
            refname=self.refname1,
            start=self.start1,
            end=self.end1,
            name=self.name,
            score=self._bed_score,
            strand=self.strand1,
        )

    @property
    @override
    def bed2(self) -> Bed6:
        """The second of the two intervals as a BED6 record, without a score BED can't hold."""
        return Bed6(
            refname=self.refname2,
            start=self.start2,
            end=self.end2,
            name=self.name,
            score=self._bed_score,
            strand=self.strand2,
        )

    @classmethod
    def from_bed6(
        cls, bed1: Bed6, bed2: Bed6, name: str | None = None, score: int | None = None
    ) -> Self:
        return cls(
            refname1=bed1.refname,
            start1=bed1.start,
            end1=bed1.end,
            refname2=bed2.refname,
            start2=bed2.start,
            end2=bed2.end,
            name=name,
            score=score,
            strand1=bed1.strand,
            strand2=bed2.strand,
        )


_Keep: TypeAlias = Callable[[bool, bool], bool]
"""Whether a base is kept, given whether it is in the first and in the second territory."""

_NONE: "array[int]" = array("q")
"""The bounds of a reference that holds no bases."""


RecordType = TypeVar("RecordType")
"""A type variable for a class of records registered with `register_locatable`."""

SpansOf: TypeAlias = Callable[[Any], Iterable["ReferenceSpan | BedLike"]]
"""A function returning the 0-based half-open spans a record is found by, or BED records."""

Locatable = TypeAliasType("Locatable", object)
"""A record bedspec can locate: a BED record, an object with a `refname`, `start` and `end`, a
record with a `spans()` method, or a record of a class registered with `register_locatable`.

It is a type alias of `object`, since a registration happens at runtime, and not a class.
"""

_REGISTRY: dict[type, SpansOf] = {}
"""The function registered for each class with `register_locatable`, its latest registration's."""

_RESOLVED: dict[type, SpansOf | None] = {}
"""The registered function each class resolves to through its MRO, or None, until it changes."""

_UNREGISTERED: set[type] = set()
"""The classes known to resolve to no registered function, until the registry changes."""


def _registered_for(kind: type[Any]) -> SpansOf | None:
    """Return the function registered for a class or the nearest class in its MRO, if any."""
    try:
        return _RESOLVED[kind]
    except KeyError:
        spans_of: SpansOf | None = None
        if not issubclass(kind, BedLike):
            spans_of = next((_REGISTRY[base] for base in kind.__mro__ if base in _REGISTRY), None)
        _RESOLVED[kind] = spans_of
        if spans_of is None:
            _UNREGISTERED.add(kind)
        return spans_of


def _forget_resolutions() -> None:
    """Forget which function each class resolves to, after the registry changes."""
    _RESOLVED.clear()
    _UNREGISTERED.clear()


@dataclass(slots=True, eq=False)
class _Frame:
    """One registration of a function for a class, made by a call or for a block."""

    spans_of: SpansOf
    in_block: bool


_CHAINS: dict[type, list[_Frame]] = {}
"""The registrations of each class in the order they were made, the last one in effect."""


def _settle(kind: type) -> None:
    """Register the function of a class's latest registration, or none, after its chain changes."""
    chain = _CHAINS.get(kind)
    if chain:
        _REGISTRY[kind] = chain[-1].spans_of
    else:
        _ = _CHAINS.pop(kind, None)
        _ = _REGISTRY.pop(kind, None)
    _forget_resolutions()


def _after_blocks(chain: list[_Frame]) -> int:
    """Return where the registrations made on their own since a chain's latest block begin."""
    return next((at + 1 for at in range(len(chain) - 1, -1, -1) if chain[at].in_block), 0)


class _Registration(AbstractContextManager[None]):
    """A registration that holds until replaced or, entered in a `with` statement, for the block."""

    def __init__(self, kind: type, spans_of: SpansOf) -> None:
        self._kind: type = kind
        self._spans_of: SpansOf = spans_of
        chain = _CHAINS.setdefault(kind, [])
        since = _after_blocks(chain)
        self._replaced: list[_Frame] = chain[since:]
        del chain[since:]
        self._call: _Frame = _Frame(spans_of, in_block=False)
        chain.append(self._call)
        self._blocks: list[_Frame] = []
        _settle(kind)

    @override
    def __enter__(self) -> None:
        """Enter the block this registration holds for, registering it again if it was replaced."""
        _ = super().__enter__()
        chain = _CHAINS.setdefault(self._kind, [])
        if not self._call.in_block and chain and chain[-1] is self._call:
            self._call.in_block = True
            chain[-1:-1] = self._replaced
            self._replaced = []
            self._blocks.append(self._call)
            return
        frame = _Frame(self._spans_of, in_block=True)
        chain.append(frame)
        self._blocks.append(frame)
        _settle(self._kind)

    @override
    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        """Undo this registration's latest block, or do nothing if it was never entered.

        Only the block's own registration is undone: one made on its own inside the block holds,
        and a block exiting while a later block is still open, as a closed generator's can, leaves
        the later block in place.
        """
        if not self._blocks:
            return
        frame = self._blocks.pop()
        chain = _CHAINS.get(self._kind, [])
        at = next((index for index, held in enumerate(chain) if held is frame), None)
        if at is not None:
            del chain[at]
            _settle(self._kind)


def register_locatable(
    kind: type[RecordType], spans: Callable[[RecordType], Iterable[ReferenceSpan | BedLike]]
) -> AbstractContextManager[None]:
    """Register how detectors and territories find the spans of a class of records.

    `spans` returns the 0-based half-open spans a record is found by, such as `Bed3` records, or
    `Bed6` records when strand matters; a BED record it returns adds its own `spans()`, and
    returning none means the record is found by nothing. It is used for the class and its
    subclasses, before anything else, replacing any earlier registration of the class.

    Called on its own, the registration holds until another replaces it, even when made inside a
    `with` block, and nothing undoes it. Used in a `with` statement, it holds only until the block
    exits, when what was registered before it was made, or nothing, is restored; one replaced
    before its block is entered holds again for the block. A BED record is always found by its
    own `spans()`, even when a parent class of it is registered.

    Raises:
        TypeError: If `kind` is not a class, is `object`, a `Protocol`, or a BED class, or if
            `spans` is not callable.
    """
    if not isinstance(kind, type) or kind is object or is_protocol(kind):  # pyright: ignore[reportUnnecessaryIsInstance]
        raise TypeError(f"Only a class of records can be registered, not {kind!r}!")
    if issubclass(kind, BedLike):
        raise TypeError(
            "A BED record is found by its own spans: override spans() in a subclass of"
            + f" {kind.__name__} instead of registering it!"
        )
    if not callable(spans):
        raise TypeError(f"spans must be a function returning spans, not {spans!r}!")  # pyright: ignore[reportUnreachable]
    return _Registration(kind, spans)


def _registered_spans(spans_of: SpansOf, feature: object) -> tuple[ReferenceSpan, ...]:
    """Return the spans a registered function returns for a record, a BED record's own spans().

    Raises:
        TypeError: If the function returns one span, or anything else but an iterable of them.
    """
    returned: Any = spans_of(feature)
    if type(returned) not in (list, tuple):
        if hasattr(returned, "refname") or hasattr(returned, "spans"):
            raise TypeError(
                "A function registered with register_locatable() returns an iterable of spans,"
                + f" not one span: return [span] instead of {returned!r}!"
            )
        if not hasattr(returned, "__iter__"):
            raise TypeError(
                "A function registered with register_locatable() returns an iterable of spans,"
                + f" not {returned!r}: return [] for a record found by nothing!"
            )
    spans: list[ReferenceSpan] = []
    for span in returned:
        method = getattr(span.__class__, "spans", None)
        if method is None or method is SimpleBed.spans or not isinstance(span, BedLike):
            spans.append(span)
        else:
            spans.extend(span.spans())
    return tuple(spans)


class _UnlocatableError(TypeError):
    """Raised for a record whose spans cannot be found."""


_EXTENSIONS: dict[str, str] = {
    "Bio": "biopython",
    "cyvcf2": "cyvcf2",
    "fgpyo": "fgpyo",
    "mappy": "mappy",
    "pybedtools": "pybedtools",
    "pybwa": "pybwa",
    "pysam": "pysam",
    "captainslog": "captainslog",
}
"""The module of `bedspec.ext` with functions for each library, by the library's package."""


def _unlocatable(feature: object) -> _UnlocatableError:
    """Return the error for a record whose spans cannot be found, naming a module that may help."""
    kind = type(feature)
    extension = _EXTENSIONS.get(kind.__module__.partition(".")[0])
    module = "bedspec.ext" if extension is None else f"bedspec.ext.{extension}"
    return _UnlocatableError(
        f"Cannot find the spans of a record of type {kind.__module__}.{kind.__qualname__}:"
        + " register a function returning them with register_locatable(), or use one from"
        + f" {module}; a registration made for a with block ends when the block exits!"
    )


def _spans(feature: Locatable) -> Iterable[ReferenceSpan]:
    """Return the spans a feature is found by.

    In order: the function registered for its class, the spans of a BED record, the feature itself
    if it has a `refname`, `start` and `end`, or what its `spans()` method returns.

    Raises:
        TypeError: If none of these finds the spans of the feature.
    """
    if _REGISTRY:
        kind = type(feature)
        spans_of = None if kind in _UNREGISTERED else _registered_for(kind)
        if spans_of is not None:
            return _registered_spans(spans_of, feature)
    if isinstance(feature, BedLike):
        return feature.spans()
    record: Any = feature
    try:
        _ = record.refname, record.start, record.end
        return (record,)
    except (AttributeError, KeyError):
        pass
    try:
        spans: Any = record.spans
    except (AttributeError, KeyError):
        spans = None
    if callable(spans):
        return cast("Iterable[ReferenceSpan]", spans())
    raise _unlocatable(feature)


def _merged(spans: list[tuple[int, int]]) -> "array[int]":
    """Return the start and end of each of the fewest spans holding the bases of the given spans."""
    bounds = array("q")
    for start, end in sorted(spans):
        if bounds and start <= bounds[-1]:
            bounds[-1] = max(bounds[-1], end)
        else:
            bounds.extend((start, end))
    return bounds


def _grouped(spans: Iterable[ReferenceSpan]) -> dict[str, "array[int]"]:
    """Return the merged bounds of the given spans on each reference, checking every span.

    Raises:
        ValueError: If a span has no reference name, starts before 0, or ends before it starts.
    """
    starts_and_ends: dict[str, list[tuple[int, int]]] = {}
    for span in spans:
        _check_span(span.refname, span.start, span.end)
        if span.start < span.end:
            starts_and_ends.setdefault(span.refname, []).append((span.start, span.end))
    return {refname: _merged(pairs) for refname, pairs in starts_and_ends.items()}


def _held_before(bounds: "array[int]", lengths_before: "array[int]", position: int) -> int:
    """Return the number of bases held before a position, given the bases before each span."""
    index = bisect_right(bounds, position)
    held = lengths_before[index // 2]
    if index % 2 == 1:
        held += position - bounds[index - 1]
    return held


def _swept(first: "array[int]", second: "array[int]", keep: _Keep) -> "array[int]":
    """Return the bounds of the bases kept, sweeping the bounds of two references in step."""
    bounds = array("q")
    i = j = 0
    inside = False
    while i < len(first) or j < len(second):
        if j == len(second) or (i < len(first) and first[i] <= second[j]):
            position = first[i]
        else:
            position = second[j]
        if i < len(first) and first[i] == position:
            i += 1
        if j < len(second) and second[j] == position:
            j += 1
        if keep(i % 2 == 1, j % 2 == 1) is not inside:
            inside = not inside
            bounds.append(position)
    return bounds


@final
class Territory(Iterable[Bed3]):
    """An immutable set of bases on reference sequences, built from spans and BED records.

    A BED record adds every one of its `spans()`, so a `Bed2` adds its base, a `BedPE` both of its
    ends, and a `Bed12` its blocks and not its introns, any other object with a `refname`,
    `start` and `end` adds itself, and a record registered with `register_locatable` adds the
    spans its function returns. A BED record's `territory()` is the territory of its spans.
    Spans that overlap or abut are joined, since they hold the same bases either way, a
    zero-length span holds no bases and adds none, and strands are not kept.

    Territories combine like sets of bases: `a | b` holds the bases of either, `a & b` the bases
    of both, and `a - b` the bases of `a` that are not in `b`. Territories are equal when they
    hold the same bases.

    Iterating yields the fewest `Bed3` spans holding exactly these bases, by start within each
    reference, with references in the order they were first added, those of the left operand
    first.

    Building a territory sorts the spans of each reference, and combining two territories sweeps
    their spans once. Counting the bases of a span it holds with `covered_bases()` is a binary
    search of the spans of the span's reference.
    """

    __slots__ = ("_bounds", "_lengths_before")

    def __init__(self, features: Iterable[Locatable] = ()) -> None:
        """Build the territory of the given spans, BED records, and registered records.

        Raises:
            TypeError: If the spans of a feature cannot be found.
            ValueError: If a span has no reference name, starts before 0, or ends before it starts.
        """
        self._bounds: dict[str, array[int]] = _grouped(chain.from_iterable(map(_spans, features)))
        self._lengths_before: dict[str, array[int]] = {}

    @property
    def length(self) -> int:
        """The number of bases in this territory."""
        return sum(sum(bounds[1::2]) - sum(bounds[::2]) for bounds in self._bounds.values())

    def contains(self, refname: str, position: int) -> bool:
        """Return whether the base at a 0-based position on a reference is in this territory."""
        bounds = self._bounds.get(refname)
        return bounds is not None and bisect_right(bounds, position) % 2 == 1

    def __contains__(self, feature: object) -> bool:
        """Return whether this territory holds every base of every span of a feature.

        A zero-length span is held when either base beside it is. A feature with no spans, like an
        unmapped read, or whose spans cannot be found, is not held.
        """
        try:
            spans = tuple(_spans(feature))
        except _UnlocatableError:
            return False
        if not spans:
            return False
        for span in spans:
            bounds = self._bounds.get(span.refname, _NONE)
            index = bisect_right(bounds, span.start)
            if index % 2 == 1:
                if span.end > bounds[index]:
                    return False
            elif not (span.start == span.end and index > 0 and bounds[index - 1] == span.start):
                return False
        return True

    def covered_bases(self, feature: Locatable) -> int:
        """Return the number of bases of a feature that this territory holds.

        The bases of a feature are those of its `territory()`, so a base two of its spans share is
        counted once and a `Bed12` is counted by its blocks. Strands are ignored, and a zero-length
        span, or a span on a reference this territory holds no bases on, has none held.

        Raises:
            TypeError: If the spans of the feature cannot be found, or a span's start or end is not
                an integer.
            ValueError: If a span has no reference name, starts before 0, or ends before it starts.
        """
        return self._covered(feature)[0]

    def covered_fraction(self, feature: Locatable) -> float:
        """Return the fraction of the bases of a feature that this territory holds.

        The fraction is `covered_bases()` divided by the length of the feature's `territory()`.

        Raises:
            TypeError: If the spans of the feature cannot be found, or a span's start or end is not
                an integer.
            ValueError: If a span is invalid, or if the feature holds no bases, like a zero-length
                span or an unmapped read.
        """
        covered, length = self._covered(feature)
        if length == 0:
            raise ValueError(f"The fraction of a feature with no bases is undefined: {feature!r}")
        return covered / length

    def _covered(self, feature: Locatable) -> tuple[int, int]:
        """Return the number of bases of a feature this territory holds, and the feature's bases."""
        spans = tuple(_spans(feature))
        if len(spans) == 1:
            refname, start, end = spans[0].refname, index(spans[0].start), index(spans[0].end)
            _check_span(refname, start, end)
            return self._held(refname, start, end), end - start
        covered = length = 0
        for refname, bounds in _grouped(spans).items():
            for start, end in zip(bounds[::2], bounds[1::2], strict=True):
                covered += self._held(refname, start, end)
                length += end - start
        return covered, length

    def _held(self, refname: str, start: int, end: int) -> int:
        """Return the number of bases this territory holds from a start to an end on a reference."""
        bounds = self._bounds.get(refname)
        if bounds is None or start >= end:
            return 0
        lengths_before = self._lengths_before.get(refname)
        if lengths_before is None:
            lengths = (last - first for first, last in zip(bounds[::2], bounds[1::2], strict=True))
            lengths_before = array("q", accumulate(lengths, initial=0))
            self._lengths_before[refname] = lengths_before
        return _held_before(bounds, lengths_before, end) - _held_before(
            bounds, lengths_before, start
        )

    @override
    def __iter__(self) -> Iterator[Bed3]:
        """Yield the fewest spans holding exactly these bases, by reference and then by start."""
        for refname, bounds in self._bounds.items():
            for start, end in zip(bounds[::2], bounds[1::2], strict=True):
                yield Bed3(refname, start=start, end=end)

    def __bool__(self) -> bool:
        """Return whether this territory holds any bases."""
        return bool(self._bounds)

    def __or__(self, other: "Territory") -> "Territory":
        """Return the bases in this territory, the other, or both."""
        return self._combined(other, lambda first, second: first or second)

    def __and__(self, other: "Territory") -> "Territory":
        """Return the bases in both this territory and the other."""
        return self._combined(other, lambda first, second: first and second)

    def __sub__(self, other: "Territory") -> "Territory":
        """Return the bases in this territory that are not in the other."""
        return self._combined(other, lambda first, second: first and not second)

    def _combined(self, other: object, keep: _Keep) -> "Territory":
        """Return the bases kept, reference by reference, or NotImplemented for a non-territory."""
        if not isinstance(other, Territory):
            return NotImplemented  # type: ignore[no-any-return]
        combined = Territory()
        for refname in dict.fromkeys(chain(self._bounds, other._bounds)):
            first, second = self._bounds.get(refname, _NONE), other._bounds.get(refname, _NONE)
            bounds = _swept(first, second, keep)
            if bounds:
                combined._bounds[refname] = bounds
        return combined

    @override
    def __getstate__(self) -> tuple[None, dict[str, Any]]:
        """Return the bases of this territory to pickle, without the sums cached by queries."""
        return None, {"_bounds": self._bounds}

    def __setstate__(self, state: tuple[None, dict[str, Any]]) -> None:
        """Restore the bases of a pickled territory, with no sums cached by queries."""
        self._bounds = state[1]["_bounds"]
        self._lengths_before = {}

    @override
    def __eq__(self, other: object) -> bool:
        """Return whether two territories hold the same bases."""
        if not isinstance(other, Territory):
            return NotImplemented
        return self._bounds == other._bounds

    @override
    def __hash__(self) -> int:
        """Return a hash of the bases in this territory."""
        return hash(
            frozenset((refname, bounds.tobytes()) for refname, bounds in self._bounds.items())
        )

    @override
    def __repr__(self) -> str:
        """Return a representation of this territory that builds it again."""
        return f"{type(self).__name__}({list(self)!r})"
