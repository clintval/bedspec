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
"""The suffix each kind of index adds to the path of its BGZF file."""


DESCRIPTORS: tuple[str, ...] = (
    "/dev/stdin",
    "/dev/stdout",
    "/dev/stderr",
    "/dev/fd/*",
    "/proc/*/fd/*",
    "/proc/*/task/*/fd/*",
)
"""Paths of open file descriptors, which can be written to but not replaced."""


def is_replaceable(path: Path) -> bool:
    """Return True if another file can be moved over a path.

    This is true of regular files and paths that do not exist yet. It is false for pipes, devices,
    and links to an open descriptor like `/dev/stdout`, even if that is redirected to a file.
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
    """Raise any OSError with the path the user gave, not the path of the temporary file."""
    try:
        yield
    except OSError as error:
        raise OSError(error.errno, error.strerror, str(path)) from error


class _StagedPath:
    """A hidden temporary file in the same directory as the file it will replace."""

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
        """Copy the permissions of the existing file, if there is one."""
        if self._mode is not None:
            self.path.chmod(self._mode)

    def back_up(self) -> None:
        """Hard link the existing file to a backup, if the file system supports it."""
        if self._mode is not None:
            with suppress(OSError):
                os.link(self._target, self._old)

    def move(self) -> None:
        """Move the temporary file over its target."""
        with _reported_for(self._given):
            _ = self.path.replace(self._target)
        self._moved = True

    def restore(self) -> None:
        """Undo the move, if there was one. An old file is only restored if it was backed up."""
        if not self._moved:
            self.forget()
        elif self._old.exists():
            _ = self._old.replace(self._target)
        elif self._mode is None:
            self._target.unlink()

    def forget(self) -> None:
        """Delete the backup, if there is one, ignoring any error."""
        with suppress(OSError):
            self._old.unlink()


def _close_and_remove(handle: TextIO, paths: list[Path], pid: int) -> None:
    """Close the handle and delete the files, but only in the process that created them."""
    if os.getpid() != pid:
        return
    try:
        with suppress(OSError, ValueError):
            handle.close()
    finally:
        for path in paths:
            path.unlink(missing_ok=True)


class StagedBgzf:
    """A BGZF file and optional index, written to temporary files and moved into place by `keep`.

    If `keep` is never called, the temporary files are deleted by `discard`, by garbage collection,
    or when the program exits. Pipes and devices cannot be replaced, so they are written directly.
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
            if index is not None and index_path is None and (file != path or path.is_file()):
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
        """Return a temporary file to write to, or the path itself if it cannot be replaced."""
        if not is_replaceable(path):
            return path
        staged = _StagedPath(path)
        self._staged.append(staged)
        return staged.path

    @property
    def pending(self) -> bool:
        """Whether neither `keep` nor `discard` has finished yet."""
        return self._remove.alive

    def keep(self) -> None:
        """Close the file, then move it and its index into place.

        After an indexing error, pybgzf closes quietly and deletes the index, so a missing index
        means the file is incomplete. On any error the temporary files are deleted, and the old file
        is put back if it was already replaced.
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
            with suppress(OSError):
                self.discard()
            for staged in self._staged:
                staged.restore()
            raise
        _ = self._remove.detach()
        for staged in self._staged:
            staged.forget()

    def discard(self) -> None:
        """Close the file and delete the temporary files."""
        _ = self._remove()
