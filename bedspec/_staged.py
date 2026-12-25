import errno
import os
import stat
import weakref
from collections.abc import Generator
from contextlib import contextmanager
from contextlib import suppress
from pathlib import Path
from secrets import token_hex
from typing import TextIO

import pybgzf
from pybgzf import Columns
from pybgzf import IndexFormat

INDEX_SUFFIXES: dict[IndexFormat, str] = {IndexFormat.CSI: ".csi", IndexFormat.TBI: ".tbi"}
"""What is added to the path of a BGZF file to find each kind of index of it."""


DESCRIPTORS: tuple[str, ...] = (
    "/dev/stdin",
    "/dev/stdout",
    "/dev/stderr",
    "/dev/fd/*",
    "/proc/*/fd/*",
    "/proc/*/task/*/fd/*",
)
"""Paths reaching a file through an open descriptor, which only that descriptor may write."""


def is_replaceable(path: Path) -> bool:
    """Return True if a path is a regular file, or nothing yet, rather than a pipe or device.

    A path reaching one of the `DESCRIPTORS`, directly or through symbolic links, is not replaceable
    even when the descriptor is of a regular file.
    """
    try:
        if not stat.S_ISREG(path.stat().st_mode):
            return False
    except FileNotFoundError:
        return True
    while True:
        path = path.parent.resolve() / path.name
        if any(path.match(pattern) for pattern in DESCRIPTORS):
            return False
        if not path.is_symlink():
            return True
        path = path.parent / path.readlink()


@contextmanager
def _reported_for(path: Path) -> Generator[None]:
    """Report an error about a temporary file for the path it was to replace."""
    try:
        yield
    except OSError as error:
        raise OSError(error.errno, error.strerror, str(path)) from error


class _StagedPath:
    """A new, empty file beside a path, under a hidden name, which can take the path's place."""

    def __init__(self, given: Path) -> None:
        self._given: Path = given
        self._target: Path = given.resolve()
        self._mode: int | None = None
        if self._target.exists():
            if not os.access(self._target, os.W_OK):
                raise PermissionError(errno.EACCES, os.strerror(errno.EACCES), str(given))
            self._mode = stat.S_IMODE(self._target.stat().st_mode)
        self.path: Path = self._target.with_name(f".{self._target.name}.{token_hex(4)}.tmp")
        self._old: Path = self.path.with_suffix(".old")
        self._moved: bool = False
        with _reported_for(given):
            self.path.touch(mode=0o666 if self._mode is None else 0o600, exist_ok=False)

    def copy_mode(self) -> None:
        """Give the file the permissions of the file it replaces, if there is one."""
        if self._mode is not None:
            self.path.chmod(self._mode)

    def back_up(self) -> None:
        """Keep the file to be replaced under another name, where the file system has hard links."""
        if self._mode is not None:
            with suppress(OSError):
                os.link(self._target, self._old)

    def move(self) -> None:
        """Move the file into place."""
        with _reported_for(self._given):
            _ = self.path.replace(self._target)
        self._moved = True

    def restore(self) -> None:
        """Put back what the path held, if the file was moved into place."""
        if not self._moved:
            self.forget()
        elif self._old.exists():
            _ = self._old.replace(self._target)
        elif self._mode is None:
            self._target.unlink()

    def forget(self) -> None:
        """Remove the backup, if there is one and no other process holds it open."""
        with suppress(OSError):
            self._old.unlink()


def _close_and_remove(handle: TextIO, paths: list[Path], pid: int) -> None:
    """Close a handle and remove its files, unless in a forked child, whose parent owns them."""
    if os.getpid() != pid:
        return
    try:
        with suppress(OSError, ValueError):
            handle.close()
    finally:
        for path in paths:
            path.unlink(missing_ok=True)


class StagedBgzf:
    """A BGZF file, and any index of it, written beside their paths and moved there when kept.

    The files are removed when discarded, or when this is collected or the program exits first.
    A path that is a pipe or device cannot be replaced, so it is written in place.
    """

    def __init__(
        self,
        path: Path,
        *,
        columns: Columns | None,
        index: IndexFormat | None,
        index_path: Path | str | None,
        threads: int,
    ) -> None:
        self._given: Path = path
        self._staged: list[_StagedPath] = []
        self._index_path: Path | None = None
        try:
            file = self._stage(path)
            if index is not None and index_path is None and file != path:
                index_path = f"{path}{INDEX_SUFFIXES[index]}"
            if index_path is not None:
                self._index_path = self._stage(Path(index_path))
            self.handle: TextIO = pybgzf.writer(
                file,
                columns=columns,
                index=index,
                index_path=self._index_path,
                newline="",
                threads=threads,
            )
        except BaseException:
            for staged in self._staged:
                staged.path.unlink(missing_ok=True)
            raise
        self._remove: weakref.finalize[[TextIO, list[Path], int], StagedBgzf] = weakref.finalize(
            self, _close_and_remove, self.handle, [s.path for s in self._staged], os.getpid()
        )
        for staged in self._staged:
            staged.copy_mode()

    def _stage(self, path: Path) -> Path:
        """Return where to write a file until it is kept, which is its path if not replaceable."""
        if not is_replaceable(path):
            return path
        staged = _StagedPath(path)
        self._staged.append(staged)
        return staged.path

    @property
    def pending(self) -> bool:
        """Whether the files are still to be kept or discarded."""
        return self._remove.alive

    def keep(self) -> None:
        """Close the file and move it into place, and then its index, or neither after an error.

        A file whose index could not be built was left unfinished, so it is removed instead.
        """
        try:
            self.handle.close()
            if self._index_path is not None and not self._index_path.exists():
                raise ValueError(f"Could not index the file, so it was not written: {self._given}")
            if len(self._staged) > 1:
                self._staged[0].back_up()
            for staged in self._staged:
                staged.move()
        except BaseException:
            self.discard()
            for staged in self._staged:
                staged.restore()
            raise
        _ = self._remove.detach()
        for staged in self._staged:
            staged.forget()

    def discard(self) -> None:
        """Close and remove the file and its index, leaving their paths as they were."""
        _ = self._remove()
