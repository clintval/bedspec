import dataclasses
import gzip
import struct
import zlib
from collections.abc import Iterable
from collections.abc import Iterator
from collections.abc import Mapping
from pathlib import Path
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
    same order, of the same lengths.

    Args:
        lengths: the length of each reference by its name, or pairs of a name and a length, in
            order.

    Raises:
        ValueError: If a reference is given twice, has no name, or has a negative length.
    """

    __slots__ = ("_lengths",)

    def __init__(self, *, lengths: Mapping[str, int] | Iterable[tuple[str, int]]) -> None:
        pairs: Iterable[tuple[str, int]] = (
            cast("Mapping[str, int]", lengths).items() if isinstance(lengths, Mapping) else lengths
        )
        held: dict[str, int] = {}
        for name, length in pairs:
            if not name:
                raise ValueError("A reference must have a name!")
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
        """Return whether a mapping holds the same references, in the same order and lengths."""
        if not isinstance(other, Mapping):
            return NotImplemented
        return list(self._lengths.items()) == list(other.items())  # pyright: ignore[reportUnknownArgumentType]

    @override
    def __hash__(self) -> int:
        """Return a hash of the references, in order, and their lengths."""
        return hash(tuple(self._lengths.items()))

    @override
    def __repr__(self) -> str:
        """Return a representation of these lengths that builds them again."""
        return f"{type(self).__name__}(lengths={self._lengths!r})"

    def clamp(self, *, feature: _SimpleBedType) -> _SimpleBedType:
        """Return a BED record ending no later than the end of its reference.

        A record within its reference is returned as it is, and any other is copied with its end
        moved to the end of its reference by `dataclasses.replace`, so it keeps its type and is
        checked like any other record.

        Raises:
            ValueError: If the reference is not one of these, or the record starts past its end.
        """
        try:
            length = self._lengths[feature.refname]
        except KeyError:
            raise ValueError(f"The reference {feature.refname!r} is not one of these!") from None
        if feature.start > length:
            raise ValueError(
                f"The record starts past the end of {feature.refname!r} at {length}: {feature!r}"
            )
        if feature.end <= length:
            return feature
        return dataclasses.replace(feature, end=length)

    def territory(self) -> Territory:
        """Return the bases of every reference, from its start to its end."""
        return Territory(Bed3(name, start=0, end=length) for name, length in self._lengths.items())

    @classmethod
    def from_path(cls, *, path: Path | str) -> Self:
        """Read the references from a FASTA index, a sequence dictionary, or a SAM or BAM header.

        A FASTA file is read from the index beside it, its path plus `.fai`, or else from the
        sequence dictionary beside it, its path with `.dict` in place of its suffixes.

        Raises:
            ValueError: If the file is of another kind, a FASTA file has neither beside it, a
                reference has no length, or a BAM file is not one.
        """
        path = Path(path)
        suffixes = [suffix.lower() for suffix in path.suffixes]
        last = suffixes[-1] if suffixes else ""
        if last == ".fai":
            return cls(lengths=_index_lengths(path))
        if last in {".dict", ".sam"}:
            return cls(lengths=_header_lengths(path))
        if last == ".bam":
            return cls(lengths=_bam_lengths(path))
        compressed = last in _COMPRESSED_SUFFIXES
        content = suffixes[:-1] if compressed else suffixes
        if content and content[-1] in _FASTA_SUFFIXES:
            index = path.with_name(f"{path.name}.fai")
            if index.exists():
                return cls(lengths=_index_lengths(index))
            stem = path.name
            for _ in range(2 if compressed else 1):
                stem = stem.removesuffix(Path(stem).suffix)
            dictionary = path.with_name(f"{stem}.dict")
            if dictionary.exists():
                return cls(lengths=_header_lengths(dictionary))
            raise ValueError(
                f"Found neither {index.name} nor {dictionary.name} beside {path}: index it with"
                + " samtools faidx first!"
            )
        raise ValueError(
            f"Cannot read the references of {path}: give a .fai, .dict, .sam or .bam file, or a"
            + " FASTA file indexed beside it!"
        )


def _index_lengths(path: Path) -> Iterator[tuple[str, int]]:
    """Yield the name and length of each reference of a FASTA index, in order."""
    with path.open() as handle:
        for line in handle:
            if line.strip():
                name, length, *_ = line.split("\t", 2)
                yield name, int(length)


def _header_lengths(path: Path) -> Iterator[tuple[str, int]]:
    """Yield the name and length of each reference of a SAM header or sequence dictionary.

    Raises:
        ValueError: If a reference has no name or no length.
    """
    with path.open() as handle:
        for line in handle:
            if not line.startswith("@"):
                return
            if line.startswith("@SQ"):
                tags = {field[:2]: field[3:] for field in line.rstrip("\n").split("\t")[1:]}
                if "SN" not in tags or "LN" not in tags:
                    raise ValueError(f"A reference of {path} has no SN or LN: {line.rstrip()!r}")
                yield tags["SN"], int(tags["LN"])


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
