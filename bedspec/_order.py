from collections.abc import Iterable
from pathlib import Path
from typing import Any
from typing import final

from typing_extensions import Self

from bedspec._bedspec import _REGISTRY  # pyright: ignore[reportPrivateUsage]
from bedspec._bedspec import _UNREGISTERED  # pyright: ignore[reportPrivateUsage]
from bedspec._bedspec import Locatable
from bedspec._bedspec import _registered_for  # pyright: ignore[reportPrivateUsage]
from bedspec._bedspec import _spans  # pyright: ignore[reportPrivateUsage]
from bedspec._reference import ReferenceLengths


@final
class ReferenceOrder:
    """An order of reference sequences, to sort records by reference, then start, then end.

    Called with a record, it returns the record's sort key, the place of its reference in this
    order, then its start, then its end, so it can be the key of `sorted()` or of a sorter that
    spills to disk. A record is located as detectors locate a query: by the function registered
    for its class, by its whole extent if it has a `refname`, `start` and `end`, or else by its
    first span. A record with no spans sorts after every other record.

    Args:
        names: the names of the reference sequences, in order, or a `ReferenceLengths`.

    Raises:
        ValueError: If a name is given twice.
    """

    __slots__ = ("_places",)

    def __init__(self, names: Iterable[str]) -> None:
        places: dict[str, int] = {}
        for name in names:
            if name in places:
                raise ValueError(f"The reference {name!r} is named twice!")
            places[name] = len(places)
        self._places: dict[str, int] = places

    def __call__(self, record: Locatable) -> tuple[int, int, int]:
        """Return a record's sort key: its reference's place in this order, its start and end.

        Raises:
            ValueError: If the record's reference is not in this order.
            TypeError: If the spans of the record cannot be found.
        """
        located: Any = record
        if not (_REGISTRY and type(record) not in _UNREGISTERED and _registered_for(type(record))):
            try:
                refname, start, end = located.refname, located.start, located.end
            except (AttributeError, KeyError):
                pass
            else:
                return self._place(refname), start, end
        first = next(iter(_spans(record)), None)
        if first is None:
            return len(self._places), 0, 0
        return self._place(first.refname), first.start, first.end

    def _place(self, refname: str) -> int:
        """Return the place of a reference in this order."""
        try:
            return self._places[refname]
        except KeyError:
            raise ValueError(f"The reference {refname!r} is not in this order!") from None

    @classmethod
    def from_path(cls, path: Path | str) -> Self:
        """Read the order of references from a FASTA index, a sequence dictionary, or a SAM or BAM.

        A FASTA file is ordered by the index beside it, its path plus `.fai`, or else by the
        sequence dictionary beside it, its path with `.dict` in place of its suffixes.

        The file is read as by `ReferenceLengths.from_path()`, so every reference must have a name
        and an integer length.

        Raises:
            ValueError: If the file is of another kind, a FASTA file has neither beside it, a BAM
                file is not one, or a line of an index or header is malformed: it has no name, no
                length (an `@SQ` line with no `LN` tag, or an index line with one column), or a
                length that is not an integer.
        """
        return cls(ReferenceLengths.from_path(path))
