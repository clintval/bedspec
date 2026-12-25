import errno
import gc
import os
import stat
import subprocess
import sys
import textwrap
from io import StringIO
from pathlib import Path
from threading import Thread
from typing import Any
from typing import TextIO

import pytest
from pybgzf import IndexedReader
from pybgzf import IndexFormat
from typeline import WriterOptions
from typing_extensions import Unpack
from typing_extensions import override

from bedspec import Bed3
from bedspec import BedReader
from bedspec import BedType
from bedspec import BedWriter

BEDS = [Bed3("chr1", start=1, end=5), Bed3("chr1", start=3, end=9), Bed3("chr2", start=0, end=2)]
OLD = [Bed3("chr9", start=7, end=8)]

INDEXES = pytest.mark.parametrize(
    "index,suffix", [(IndexFormat.CSI, ".csi"), (IndexFormat.TBI, ".tbi")], ids=["CSI", "TBI"]
)
POSIX = pytest.mark.skipif(sys.platform == "win32", reason="needs POSIX")


class RunError(Exception):
    """An error raised on purpose inside a writer's `with` block."""


def write(path: Path, beds: list[Bed3], **options: Any) -> None:
    """Write BED records to a path."""
    with BedWriter.from_path[Bed3](path, **options) as writer:
        writer.write_all(beds)


def contents(directory: Path) -> dict[str, bytes]:
    """Return what every file in a directory holds, by name."""
    return {path.name: path.read_bytes() for path in directory.iterdir()}


@pytest.fixture
def old(tmp_path: Path) -> Path:
    """A BGZF file with a tabix index, alone in its directory."""
    path = tmp_path / "test.bed.gz"
    write(path, OLD, index=IndexFormat.TBI)
    return path


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("index", [None, *IndexFormat])
def test_atomic_bgzf_is_the_same_as_bgzf_written_in_place(
    index: IndexFormat | None, threads: int, tmp_path: Path
) -> None:
    """Test that an atomic writer writes the files a writer in place does, and no others."""
    for name, atomic in [("in_place", False), ("atomic", True)]:
        (tmp_path / name).mkdir()
        path = tmp_path / name / "test.bed.gz"
        write(path, BEDS, atomic=atomic, index=index, threads=threads)

    assert contents(tmp_path / "atomic") == contents(tmp_path / "in_place")


@pytest.mark.parametrize("name", ["test.bed", "test.bed.bz2", "test.bed.xz"])
def test_other_paths_are_written_atomically(name: str, tmp_path: Path) -> None:
    """Test that a path without a BGZF suffix is left alone until its writer is closed."""
    path = tmp_path / name
    write(path, OLD)
    before = path.read_bytes()
    with BedWriter.from_path[Bed3](path, atomic=True) as writer:
        writer.write_all(BEDS)
        assert path.read_bytes() == before

    assert [p.name for p in tmp_path.iterdir()] == [name]
    assert list(BedReader.from_path[Bed3](path)) == BEDS


def test_the_file_and_its_index_are_left_alone_until_the_writer_is_closed(old: Path) -> None:
    """Test that both paths keep what they held while hidden temporary files are written."""
    before = contents(old.parent)
    writer = BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI)
    writer.write_all(BEDS)

    during = contents(old.parent)
    assert {name: during.pop(name) for name in before} == before
    assert len(during) == 2
    assert all(name.startswith(".test.bed.gz.") and name.endswith(".tmp") for name in during)

    writer.close()
    writer.close()
    assert contents(old.parent).keys() == before.keys()
    with IndexedReader(old) as reader:
        assert list(reader.query("chr1", 5, 6)) == ["chr1\t3\t9"]


def test_a_with_block_that_raises_leaves_the_file_and_its_index_as_they_were(old: Path) -> None:
    """Test that an exception leaving a `with` block discards what was written."""
    before = contents(old.parent)
    with (
        pytest.raises(RunError),
        BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI) as writer,
    ):
        writer.write(BEDS[0])
        raise RunError

    assert contents(old.parent) == before


def test_a_discarded_writer_leaves_the_file_and_its_index_as_they_were(old: Path) -> None:
    """Test that only the first of discard and close does anything."""
    before = contents(old.parent)
    writer = BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI)
    writer.write(BEDS[0])
    writer.discard()
    writer.close()
    assert contents(old.parent) == before

    writer = BedWriter.from_path[Bed3](old, atomic=True)
    writer.close()
    writer.discard()
    assert list(BedReader.from_path[Bed3](old)) == []


@INDEXES
def test_a_file_that_could_not_be_indexed_is_not_moved_into_place(
    index: IndexFormat, suffix: str, tmp_path: Path
) -> None:
    """Test that closing after an indexing error fails, since the file was left unfinished."""
    path = tmp_path / "test.bed.gz"
    write(path, OLD, index=index)
    before = contents(tmp_path)
    assert before.keys() == {"test.bed.gz", f"test.bed.gz{suffix}"}

    writer = BedWriter.from_path[Bed3](path, atomic=True, index=index)
    writer.write(BEDS[1])
    with pytest.raises(ValueError, match="line 2: records are not sorted"):
        writer.write(BEDS[0])
    with pytest.raises(ValueError, match=r"Could not index the file, .*test\.bed\.gz"):
        writer.close()

    assert contents(tmp_path) == before


def test_an_index_path_is_written_atomically(tmp_path: Path) -> None:
    """Test that an index written elsewhere is moved there when the writer is closed."""
    path = tmp_path / "test.bed.gz"
    index_path = tmp_path / "indexes" / "test.tbi"
    index_path.parent.mkdir()
    _ = index_path.write_bytes(b"old")
    with BedWriter.from_path[Bed3](
        path, atomic=True, index=IndexFormat.TBI, index_path=index_path
    ) as writer:
        writer.write_all(BEDS)
        assert index_path.read_bytes() == b"old"

    assert [p.name for p in index_path.parent.iterdir()] == ["test.tbi"]
    with IndexedReader(path, index_path=index_path) as reader:
        assert list(reader.query("chr2", 0, 1)) == ["chr2\t0\t2"]


def test_a_refused_writer_leaves_no_files(tmp_path: Path) -> None:
    """Test that nothing is left when the options, or the writer once opened, are refused."""

    class Refusing(BedWriter[BedType]):
        """A writer that refuses any handle that is not in memory."""

        @override
        def __init__(self, handle: TextIO, /, **options: Unpack[WriterOptions]) -> None:
            if not isinstance(handle, StringIO):
                raise RunError
            super().__init__(handle, **options)

    path = tmp_path / "test.bed.gz"
    with pytest.raises(ValueError, match="threads"):
        _ = BedWriter.from_path[Bed3](path, atomic=True, index=IndexFormat.TBI, threads=0)
    with pytest.raises(RunError):
        _ = Refusing.from_path[Bed3](path, atomic=True)

    assert list(tmp_path.iterdir()) == []


def test_a_header_that_cannot_be_written_leaves_the_file_as_it_was(
    old: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that a failure to write the pending header on close discards the file."""
    before = contents(old.parent)
    writer = BedWriter.from_path[Bed3](old, atomic=True, header=True)

    def refuse(_: str) -> int:
        raise RunError

    monkeypatch.setattr(writer._handle, "write", refuse)  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(RunError):
        writer.close()

    assert contents(old.parent) == before


def test_a_failed_move_leaves_the_file_and_its_index_as_they_were(
    old: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that an error moving the file into place is reported for its path."""
    before = contents(old.parent)

    def refuse(_self: Path, _target: Path) -> Path:
        raise PermissionError(errno.EACCES, "in use")

    monkeypatch.setattr(Path, "replace", refuse)
    with pytest.raises(PermissionError) as error:
        write(old, BEDS, atomic=True, index=IndexFormat.TBI)

    assert error.value.filename == str(old)
    assert contents(old.parent) == before


@pytest.mark.parametrize("replacing", [True, False])
def test_a_failed_move_of_the_index_leaves_the_file_as_it_was(
    replacing: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that a file already moved into place is taken back when its index cannot be moved."""
    path = tmp_path / "test.bed.gz"
    if replacing:
        write(path, OLD, index=IndexFormat.TBI)
    before = contents(tmp_path)
    replace = Path.replace

    def refuse(self: Path, target: Path) -> Path:
        if target.suffix == ".tbi":
            raise PermissionError(errno.EACCES, "in use")
        return replace(self, target)

    monkeypatch.setattr(Path, "replace", refuse)
    with pytest.raises(PermissionError) as error:
        write(path, BEDS, atomic=True, index=IndexFormat.TBI)

    assert error.value.filename == f"{path}.tbi"
    assert contents(tmp_path) == before


def test_a_file_system_without_hard_links_is_written_to(
    old: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that a file and its index are replaced where the old file cannot be linked to."""

    def refuse(_source: Path, _target: Path) -> None:
        raise OSError(errno.ENOTSUP, "not supported")

    monkeypatch.setattr(os, "link", refuse)
    names = contents(old.parent).keys()
    write(old, BEDS, atomic=True, index=IndexFormat.TBI)

    assert contents(old.parent).keys() == names
    assert list(BedReader.from_path[Bed3](old)) == BEDS


def test_a_missing_directory_is_reported_for_the_path(tmp_path: Path) -> None:
    """Test that an error creating a temporary file is reported for the path it is to replace."""
    path = tmp_path / "missing" / "test.bed.gz"
    with pytest.raises(FileNotFoundError) as error:
        _ = BedWriter.from_path[Bed3](path, atomic=True)
    assert error.value.filename == str(path)


def test_a_writer_never_closed_leaves_the_file_as_it_was(old: Path) -> None:
    """Test that the temporary files are removed when a writer is collected."""
    before = contents(old.parent)
    writer = BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI)
    writer.write(BEDS[0])
    del writer
    _ = gc.collect()

    assert contents(old.parent) == before


@POSIX
def test_a_replaced_file_keeps_its_permissions(old: Path) -> None:
    """Test that replaced files keep their modes, and new files have the mode of any new file."""
    index = old.with_name(f"{old.name}.tbi")
    old.chmod(0o640)
    index.chmod(0o604)
    write(old, BEDS, atomic=True, index=IndexFormat.TBI)
    assert stat.S_IMODE(old.stat().st_mode) == 0o640
    assert stat.S_IMODE(index.stat().st_mode) == 0o604

    in_place, new = old.with_name("in_place.bed.gz"), old.with_name("new.bed.gz")
    write(in_place, BEDS)
    write(new, BEDS, atomic=True)
    assert new.stat().st_mode == in_place.stat().st_mode


@pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0, reason="root may write any file")
def test_a_read_only_file_is_refused(old: Path) -> None:
    """Test that a file that could not be written in place is not replaced either."""
    old.chmod(0o440)
    before = contents(old.parent)
    with pytest.raises(PermissionError) as error:
        _ = BedWriter.from_path[Bed3](old, atomic=True)

    assert error.value.filename == str(old)
    assert contents(old.parent) == before


@POSIX
def test_the_target_of_a_symbolic_link_is_replaced(tmp_path: Path) -> None:
    """Test that a link is kept, with its index beside the link, as for a file in place."""
    target = tmp_path / "data" / "target.bed.gz"
    target.parent.mkdir()
    link = tmp_path / "link.bed.gz"
    link.symlink_to(target)
    write(link, BEDS, atomic=True, index=IndexFormat.TBI)

    assert link.is_symlink()
    assert [p.name for p in target.parent.iterdir()] == [target.name]
    with IndexedReader(link) as reader:
        assert list(reader.query("chr2", 0, 1)) == ["chr2\t0\t2"]


@POSIX
def test_a_fifo_is_written_in_place(tmp_path: Path) -> None:
    """Test that a FIFO is written in place, and gets no pending header after an error."""
    fifo = tmp_path / "stream.bed.gz"
    os.mkfifo(fifo)
    streamed: list[Bed3] = []
    reader = Thread(target=lambda: streamed.extend(BedReader.from_path[Bed3](fifo)), daemon=True)
    reader.start()
    with (
        pytest.raises(RunError),
        BedWriter.from_path[Bed3](fifo, atomic=True, header=True),
    ):
        raise RunError
    reader.join(timeout=30)

    assert not reader.is_alive()
    assert streamed == []
    assert list(tmp_path.iterdir()) == [fifo]


@POSIX
@pytest.mark.parametrize("leave", ["pass", "raise RuntimeError"])
def test_a_forked_child_leaves_the_files_of_its_parent_alone(leave: str, tmp_path: Path) -> None:
    """Test that a child leaving an inherited `with` block neither writes nor moves the file."""
    path = tmp_path / "test.bed.gz"
    script = textwrap.dedent(f"""
        import os
        import sys

        from bedspec import Bed3
        from bedspec import BedWriter

        child = None
        try:
            with BedWriter.from_path[Bed3](sys.argv[1], atomic=True) as writer:
                writer.write(Bed3("chr1", start=1, end=5))
                child = os.fork()
                if child == 0:
                    {leave}
                else:
                    _ = os.waitpid(child, 0)
                    writer.write(Bed3("chr1", start=3, end=9))
        finally:
            if child == 0:
                os._exit(0)
    """)
    _ = subprocess.run([sys.executable, "-c", script, str(path)], check=True, timeout=60)

    assert [p.name for p in tmp_path.iterdir()] == [path.name]
    assert list(BedReader.from_path[Bed3](path)) == BEDS[:2]
