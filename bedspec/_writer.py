import warnings
from inspect import unwrap
from io import StringIO
from pathlib import Path
from types import TracebackType
from typing import TextIO

import pybgzf
from pybgzf import BGZF_SUFFIXES
from pybgzf import Columns
from pybgzf import IndexFormat
from typeline import Comment
from typeline import SubscriptableClassmethod
from typeline import TsvWriter
from typeline import WriterOptions
from typing_extensions import Self
from typing_extensions import Unpack
from typing_extensions import override

from bedspec._bedspec import COMMENT_PREFIXES
from bedspec._bedspec import MISSING_FIELD
from bedspec._bedspec import BedType
from bedspec._bedspec import PointBed
from bedspec._bedspec import SimpleBed
from bedspec._codecs import BED_CODECS
from bedspec._staged import StagedBgzf
from bedspec._staged import is_replaceable

BED_COMMENT_PREFIXES: tuple[str, ...] = ("#", *sorted(COMMENT_PREFIXES - {"#"}))
"""The BED comment prefixes, with the one added to comment lines that have none first."""


class BedWriter(TsvWriter[BedType]):
    """A writer for writing dataclasses into BED text data."""

    @override
    def __init__(self, handle: TextIO, /, **options: Unpack[WriterOptions]) -> None:
        """Instantiate a new BED writer.

        Args:
            handle: a file-like object to write delimited data to.
            options: the options of the writer, with BED defaults for any not given.
        """
        _ = options.setdefault("codecs", BED_CODECS)
        _ = options.setdefault("comment_prefixes", BED_COMMENT_PREFIXES)
        _ = options.setdefault("none_field", MISSING_FIELD)
        _ = options.setdefault("quoting", False)
        super().__init__(handle, **options)
        self._indexed: bool = False
        self._atomic_bgzf: bool = False
        self._staged_bgzf: StagedBgzf | None = None

    @override
    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
        /,
    ) -> bool | None:
        """Close the writer, or discard an atomic one when the `with` block raises."""
        if exc_type is not None and self._atomic_bgzf:
            self.discard()
            return None
        return super().__exit__(exc_type, exc_value, traceback)

    @override
    def write(self, record: BedType) -> None:
        """Write a record, warning when it is indexed where no index query can return it."""
        if self._indexed and getattr(record, "end", None) == 0:
            warnings.warn(
                "A zero-length feature at the start of a reference is never returned by an index"
                + f" query: {record!r}",
                UserWarning,
                stacklevel=2,
            )
        super().write(record)

    @override
    def write_comment(self, comment: str | Comment) -> None:
        """Write a comment, refusing a track or browser line when the file is being indexed.

        An index skips only lines starting with `#`, so it would read any other line as a feature.
        """
        if self._indexed:
            prefixes = self._comment_prefixes
            lines = (
                [comment.text]
                if isinstance(comment, Comment)
                else [
                    line if line.startswith(prefixes) else f"{prefixes[0]} {line}"
                    for line in comment.splitlines()
                ]
            )
            for line in lines:
                if not line.startswith("#"):
                    raise ValueError(
                        "Cannot write a track or browser line to an indexed file, which would"
                        + f" index it as a feature! Start it with '#' instead: {line!r}"
                    )
        super().write_comment(comment)

    @override
    def close(self) -> None:
        """Close the writer, moving a file written with `atomic=True` into place."""
        staged, self._staged_bgzf = self._staged_bgzf, None
        try:
            super().close()
        except BaseException:
            if staged is not None:
                staged.discard()
            raise
        if staged is not None:
            staged.keep()

    @override
    def discard(self) -> None:
        """Close the writer, removing a file written with `atomic=True`, unless already closed."""
        staged, self._staged_bgzf = self._staged_bgzf, None
        if staged is not None:
            staged.discard()
        super().discard()

    @SubscriptableClassmethod
    @classmethod
    def from_path(  # pyright: ignore[reportIncompatibleVariableOverride]
        cls,
        path: Path | str,
        /,
        *,
        atomic: bool = False,
        index: IndexFormat | None = None,
        index_path: Path | str | None = None,
        threads: int = 1,
        **options: Unpack[WriterOptions],
    ) -> Self:
        """Construct a BED writer from a file path.

        A path ending in `.gz`, `.bgz`, or `.bgzf` is written as BGZF, which any gzip reader can
        read, and can be indexed with tabix or CSI as it is written, on as many threads as given.
        Features must then be sorted by start within each reference, and each reference must be
        contiguous.
        Other paths are written as UTF-8, and compressed when they end in `.bz2` or `.xz`.
        The writer is checked before the file is opened, so a refused writer leaves a file alone.

        Args:
            path: the path to the file to write BED to.
            atomic: whether to write a temporary file beside the path, and one beside any index,
                and move them into place when the writer is closed, so neither path ever holds a
                partial file. Leaving a `with` block by an exception, or calling `discard`, removes
                them instead. The index is moved right after the file. Pipes and devices, which
                cannot be replaced, are written in place.
            index: the kind of index to write beside a BGZF file, or None to write none.
            index_path: where to write the index, instead of beside the file; required when the
                file is not a regular file, such as a FIFO.
            threads: the number of threads compressing a BGZF file.
            options: the options of the writer, with BED defaults for any not given.
        """
        path = Path(path).expanduser()
        if path.suffix not in BGZF_SUFFIXES:
            if index is not None or index_path is not None or threads != 1:
                raise ValueError(
                    "An index and threads need a BGZF path ending in .gz, .bgz, or .bgzf,"
                    + f" not: {path}"
                )
            plain: Self = unwrap(super().from_path)(cls, path, atomic=atomic, **options)
            return plain
        if index is None and index_path is not None:
            raise ValueError(f"An index_path needs an index, but none was asked for: {index_path}")
        _ = cls(StringIO(), **options)
        columns = cls._index_columns() if index is not None else None
        staged = (
            StagedBgzf(path, columns=columns, index=index, index_path=index_path, threads=threads)
            if atomic and is_replaceable(path)
            else None
        )
        handle = (
            pybgzf.writer(
                path,
                columns=columns,
                index=index,
                index_path=index_path,
                newline="",
                threads=threads,
            )
            if staged is None
            else staged.handle
        )
        try:
            writer = cls(handle, **options)
        except BaseException:
            if staged is None:
                handle.close()
            else:
                staged.discard()
            raise
        writer._indexed = index is not None
        writer._atomic_bgzf = atomic
        writer._staged_bgzf = staged
        return writer

    @classmethod
    def _index_columns(cls) -> Columns:
        """Return the columns an index reads each feature's location from, refusing BEDPE."""
        record_type = cls._parameterized_record_type
        if record_type is not None and issubclass(record_type, PointBed):
            return Columns.BED2
        if record_type is not None and issubclass(record_type, SimpleBed):
            return Columns.BED
        name = "records" if record_type is None else record_type.__name__
        raise ValueError(f"Cannot index {name} records, which do not each describe one interval!")
