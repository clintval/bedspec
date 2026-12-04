import dataclasses
import gzip
import struct
import zlib
from collections.abc import Iterable
from collections.abc import Iterator
from collections.abc import Mapping
from pathlib import Path
from typing import Any
from typing import TypeVar
from typing import cast
from typing import final

from typing_extensions import Self
from typing_extensions import override

from bedspec._bedspec import Bed3
from bedspec._bedspec import SimpleBed
from bedspec._bedspec import Territory

_FASTA_SUFFIXES = frozenset({".fa", ".fasta", ".fna"})
"""The suffixes of a FASTA file."""

_COMPRESSED_SUFFIXES = frozenset({".gz", ".bgz"})
"""The suffixes of a compressed file, after the suffix of what it holds."""

_SimpleBedType = TypeVar("_SimpleBedType", bound=SimpleBed)
"""A type variable for a BED record of one contiguous interval."""


@final
class ReferenceLengths(Mapping[str, int]):
    """The length of each reference sequence of a genome, by name, in the genome's order.

    It is an immutable mapping, so `lengths["chr1"]` is the length of chr1 and iterating yields the
    names of the references in order. Two are equal when they hold the same references, in the
    same order, of the same lengths; they are never equal to another kind of mapping, such as a
    `dict`, since a `dict` compares without regard to order.

    Args:
        lengths: the length of each reference by its name, or pairs of a name and a length, in
            order.

    Raises:
        TypeError: If a length is not an `int`, or is a `bool`.
        ValueError: If a reference is given twice, has no name, or has a negative length.
    """

    __slots__ = ("_lengths",)

    def __init__(self, lengths: Mapping[str, int] | Iterable[tuple[str, int]], /) -> None:
        pairs: Iterable[tuple[str, int]] = (
            cast("Mapping[str, int]", lengths).items() if isinstance(lengths, Mapping) else lengths
        )
        held: dict[str, int] = {}
        for name, length in pairs:
            if not name:
                raise ValueError("A reference must have a name!")
            if not isinstance(length, int) or isinstance(length, bool):  # pyright: ignore[reportUnnecessaryIsInstance]
                raise TypeError(
                    f"The length of {name!r} must be an int, not {type(length).__name__}:"
                    + f" {length!r}"
                )
            if length < 0:
                raise ValueError(f"The reference {name!r} has a negative length: {length}!")
            if name in held:
                raise ValueError(f"The reference {name!r} is given twice!")
            held[name] = length
        self._lengths: dict[str, int] = held

    @override
    def __getitem__(self, name: str) -> int:
        """Return the length of a reference."""
        return self._lengths[name]

    @override
    def __iter__(self) -> Iterator[str]:
        """Yield the names of the references, in order."""
        return iter(self._lengths)

    @override
    def __len__(self) -> int:
        """Return the number of references."""
        return len(self._lengths)

    @override
    def __eq__(self, other: object) -> bool:
        """Return whether other lengths hold the same references, in the same order and lengths."""
        if not isinstance(other, ReferenceLengths):
            return NotImplemented
        return list(self._lengths.items()) == list(other._lengths.items())

    @override
    def __hash__(self) -> int:
        """Return a hash of the references, in order, and their lengths."""
        return hash(tuple(self._lengths.items()))

    @override
    def __repr__(self) -> str:
        """Return a representation of these lengths that builds them again."""
        return f"{type(self).__name__}({self._lengths!r})"

    def clamp(self, feature: _SimpleBedType, /) -> _SimpleBedType:
        """Return a BED record ending no later than the end of its reference.

        A record within its reference, including a zero-length record at its end, is returned as it
        is. A record that starts within its reference and runs past its end is copied with its end
        moved to the end of its reference by `dataclasses.replace`, so it keeps its type and is
        checked like any other record. A thick part, as of a `Bed9` or `Bed12`, is clamped too.

        Raises:
            ValueError: If the reference is not one of these; if the record lies wholly past the
                end of its reference, starting at or past the end with a nonzero length; or if the
                clamped copy is not a valid record, as for a `Bed12` with blocks past the end,
                whose last block must end where the record does, or a `NarrowPeak` whose peak is
                past the end.
        """
        try:
            length = self._lengths[feature.refname]
        except KeyError:
            raise ValueError(f"The reference {feature.refname!r} is not one of these!") from None
        if feature.end <= length:
            return feature
        if feature.start >= length:
            raise ValueError(
                f"The record lies wholly past the end of {feature.refname!r} at {length}:"
                + f" {feature!r}"
            )
        changes: dict[str, Any] = {"end": length}
        thick_start: object = getattr(feature, "thick_start", None)
        thick_end: object = getattr(feature, "thick_end", None)
        if isinstance(thick_start, int) and isinstance(thick_end, int) and thick_end > length:
            changes["thick_start"] = min(thick_start, length)
            changes["thick_end"] = length
        try:
            return dataclasses.replace(feature, **changes)
        except ValueError as error:
            raise ValueError(
                f"Clamping {feature!r} to the end of {feature.refname!r} at {length} makes an"
                + f" invalid record: {error}"
            ) from error

    def territory(self) -> Territory:
        """Return the bases of every reference, from its start to its end.

        A zero-length reference holds no bases, so no record on it is in the territory, not even a
        zero-length one, though a zero-length record at the end of a longer reference is.
        """
        return Territory(Bed3(name, start=0, end=length) for name, length in self._lengths.items())

    @classmethod
    def from_path(cls, path: Path | str, /) -> Self:
        """Read the references from a FASTA index, a sequence dictionary, or a SAM or BAM header.

        A FASTA file is read from the index beside it, its path plus `.fai`, or else from the
        sequence dictionary beside it, its path with `.dict` in place of its suffixes.

        Raises:
            ValueError: If the file is of another kind, a FASTA file has neither beside it, a BAM
                file is not one, or a line of an index or header is malformed: it has no name or
                no length, or its length is not an integer.
        """
        path = Path(path)
        suffixes = [suffix.lower() for suffix in path.suffixes]
        last = suffixes[-1] if suffixes else ""
        if last == ".fai":
            return cls(_index_lengths(path))
        if last in {".dict", ".sam"}:
            return cls(_header_lengths(path))
        if last == ".bam":
            return cls(_bam_lengths(path))
        compressed = last in _COMPRESSED_SUFFIXES
        content = suffixes[:-1] if compressed else suffixes
        if content and content[-1] in _FASTA_SUFFIXES:
            index = path.with_name(f"{path.name}.fai")
            if index.exists():
                return cls(_index_lengths(index))
            stem = path.name
            for _ in range(2 if compressed else 1):
                stem = stem.removesuffix(Path(stem).suffix)
            dictionary = path.with_name(f"{stem}.dict")
            if dictionary.exists():
                return cls(_header_lengths(dictionary))
            raise ValueError(
                f"Found neither {index.name} nor {dictionary.name} beside {path}: index it with"
                + " samtools faidx first!"
            )
        raise ValueError(
            f"Cannot read the references of {path}: give a .fai, .dict, .sam or .bam file, or a"
            + " FASTA file indexed beside it!"
        )


def _index_lengths(path: Path) -> Iterator[tuple[str, int]]:
    """Yield the name and length of each reference of a FASTA index, in order.

    Raises:
        ValueError: If a line has no name or no tab-separated length, or its length is not an
            integer.
    """
    with path.open() as handle:
        for number, line in enumerate(handle, start=1):
            if line.strip():
                fields = line.rstrip("\n").split("\t", 2)
                if len(fields) < 2:
                    raise ValueError(
                        f"Line {number} of {path} has no tab-separated length: {line.rstrip()!r}"
                    )
                yield _reference(fields[0], fields[1], path, number, line)


def _header_lengths(path: Path) -> Iterator[tuple[str, int]]:
    """Yield the name and length of each reference of a SAM header or sequence dictionary.

    Raises:
        ValueError: If a reference has no name or no length, or its length is not an integer.
    """
    with path.open() as handle:
        for number, line in enumerate(handle, start=1):
            if not line.startswith("@"):
                return
            if line.startswith("@SQ\t"):
                tags = {field[:2]: field[3:] for field in line.rstrip("\n").split("\t")[1:]}
                if "SN" not in tags or "LN" not in tags:
                    raise ValueError(f"Line {number} of {path} has no SN or LN: {line.rstrip()!r}")
                yield _reference(tags["SN"], tags["LN"], path, number, line)


def _reference(name: str, length: str, path: Path, number: int, line: str) -> tuple[str, int]:
    """Parse the name and length of a reference on a line of a text file.

    Raises:
        ValueError: If the name is empty or the length is not an integer.
    """
    if not name:
        raise ValueError(f"Line {number} of {path} has a reference with no name: {line.rstrip()!r}")
    try:
        return name, int(length)
    except ValueError:
        raise ValueError(
            f"Line {number} of {path} has a length that is not an integer: {line.rstrip()!r}"
        ) from None


def _bam_lengths(path: Path) -> list[tuple[str, int]]:
    """Return the name and length of each reference of a BAM file's header, in order.

    Raises:
        ValueError: If the file is not a BAM file, its header is corrupt, or it ends within its
            header.
    """
    try:
        with gzip.open(path, "rb") as handle:
            if handle.read(4) != b"BAM\x01":
                raise ValueError(f"{path} is not a BAM file!")
            _ = _read_exactly(handle, _count(handle, path), path)
            lengths: list[tuple[str, int]] = []
            for _reference in range(_count(handle, path)):
                name = _read_exactly(handle, _count(handle, path), path)
                lengths.append((name.rstrip(b"\x00").decode(), _count(handle, path)))
    except (gzip.BadGzipFile, EOFError, zlib.error) as error:
        raise ValueError(f"{path} is not a BAM file!") from error
    return lengths


def _count(handle: gzip.GzipFile, path: Path) -> int:
    """Read a length or count of a BAM file's header.

    Raises:
        ValueError: If it is negative, which a BAM file's header never holds.
    """
    count = _int32(handle, path)
    if count < 0:
        raise ValueError(f"{path} has a corrupt header!")
    return count


def _read_exactly(handle: gzip.GzipFile, size: int, path: Path) -> bytes:
    """Read exactly this many bytes of a BAM file's header.

    Raises:
        ValueError: If the file ends first.
    """
    data = handle.read(size)
    if len(data) != size:
        raise ValueError(f"{path} ends within its header!")
    return data


def _int32(handle: gzip.GzipFile, path: Path) -> int:
    """Read a little-endian 32-bit integer of a BAM file's header."""
    value: int = struct.unpack("<i", _read_exactly(handle, 4, path))[0]
    return value
