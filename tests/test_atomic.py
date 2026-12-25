import errno
import gc
import gzip
import os
import stat
import subprocess
import sys
import textwrap
from contextlib import nullcontext
from io import StringIO
from pathlib import Path
from threading import Thread
from typing import Any
from typing import BinaryIO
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
    """Return the bytes of each file in a directory, keyed by file name."""
    return {path.name: path.read_bytes() for path in directory.iterdir()}


@pytest.fixture
def old(tmp_path: Path) -> Path:
    """An indexed BGZF file in a directory with nothing else in it."""
    path = tmp_path / "test.bed.gz"
    write(path, OLD, index=IndexFormat.TBI)
    return path


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("index", [None, *IndexFormat])
def test_atomic_bgzf_is_the_same_as_bgzf_written_in_place(
    index: IndexFormat | None, threads: int, tmp_path: Path
) -> None:
    """Test that atomic and regular writers produce identical files."""
    for name, atomic in [("in_place", False), ("atomic", True)]:
        (tmp_path / name).mkdir()
        path = tmp_path / name / "test.bed.gz"
        write(path, BEDS, atomic=atomic, index=index, threads=threads)

    assert contents(tmp_path / "atomic") == contents(tmp_path / "in_place")


@pytest.mark.parametrize("name", ["test.bed", "test.bed.bz2", "test.bed.xz"])
def test_other_paths_are_written_atomically(name: str, tmp_path: Path) -> None:
    """Test that plain, bzip2, and xz files are not replaced until the writer is closed."""
    path = tmp_path / name
    write(path, OLD)
    before = path.read_bytes()
    with BedWriter.from_path[Bed3](path, atomic=True) as writer:
        writer.write_all(BEDS)
        assert path.read_bytes() == before

    assert [p.name for p in tmp_path.iterdir()] == [name]
    assert list(BedReader.from_path[Bed3](path)) == BEDS


def test_the_file_and_its_index_are_left_alone_until_the_writer_is_closed(old: Path) -> None:
    """Test that records go to hidden temporary files until the writer is closed."""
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
    """Test that nothing is replaced if the `with` block raises."""
    before = contents(old.parent)
    with (
        pytest.raises(RunError),
        BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI) as writer,
    ):
        writer.write(BEDS[0])
        raise RunError

    assert contents(old.parent) == before


def test_a_discarded_writer_leaves_the_file_and_its_index_as_they_were(old: Path) -> None:
    """Test that closing after a discard does nothing, and neither does discarding after a close."""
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


def test_discarding_a_writer_in_place_closes_it_without_a_pending_header(tmp_path: Path) -> None:
    """Test that discarding a regular writer closes the file without writing its header."""
    path = tmp_path / "test.bed.gz"
    writer = BedWriter.from_path[Bed3](path, header=True)
    writer.discard()

    assert gzip.decompress(path.read_bytes()) == b""


@INDEXES
def test_a_file_that_could_not_be_indexed_is_not_moved_into_place(
    index: IndexFormat, suffix: str, tmp_path: Path
) -> None:
    """Test that closing raises after an indexing error, because the new file is incomplete."""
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
    """Test that an index in another directory is not replaced until the writer is closed."""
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


@pytest.mark.parametrize("atomic", [True, False])
@pytest.mark.parametrize("linked", [True, False])
def test_an_index_cannot_overwrite_its_own_file(linked: bool, atomic: bool, old: Path) -> None:
    """Test that an index path that is the BED path, or a link to it, is refused."""
    index_path = old
    if linked:
        index_path = old.parent / "link.tbi"
        index_path.symlink_to(old)
    before = contents(old.parent)
    with pytest.raises(ValueError, match="Cannot write an index over the file"):
        _ = BedWriter.from_path[Bed3](
            old, atomic=atomic, index=IndexFormat.TBI, index_path=index_path
        )

    assert contents(old.parent) == before


def test_a_refused_writer_leaves_no_files(tmp_path: Path) -> None:
    """Test that no temporary files are left behind if the writer cannot be created."""

    class Refusing(BedWriter[BedType]):
        """A writer that raises for any handle that is not in memory."""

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
    """Test that nothing is replaced if the header cannot be written on close."""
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
    """Test that the error has the path the user gave, not the temporary one."""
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
    """Test that the BED file is rolled back if its index cannot be moved."""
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


@pytest.mark.skipif(sys.platform == "win32" or os.geteuid() == 0, reason="root may write any file")
def test_a_file_is_rolled_back_even_if_the_new_index_cannot_be_deleted(old: Path) -> None:
    """Test that the BED file is rolled back if the directory of its index becomes read-only."""
    index_path = old.parent / "indexes" / "test.tbi"
    index_path.parent.mkdir()
    before = old.read_bytes()
    writer = BedWriter.from_path[Bed3](
        old, atomic=True, index=IndexFormat.TBI, index_path=index_path
    )
    writer.write_all(BEDS)
    index_path.parent.chmod(0o555)
    try:
        with pytest.raises(PermissionError) as error:
            writer.close()
    finally:
        index_path.parent.chmod(0o755)

    assert error.value.filename == str(index_path)
    assert old.read_bytes() == before
    assert not index_path.exists()


def test_a_file_system_without_hard_links_is_written_to(
    old: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that atomic writes still work if the old file cannot be backed up."""

    def refuse(_source: Path, _target: Path) -> None:
        raise OSError(errno.ENOTSUP, "not supported")

    monkeypatch.setattr(os, "link", refuse)
    names = contents(old.parent).keys()
    write(old, BEDS, atomic=True, index=IndexFormat.TBI)

    assert contents(old.parent).keys() == names
    assert list(BedReader.from_path[Bed3](old)) == BEDS


def test_a_failed_move_without_hard_links_leaves_no_temporary_files(
    old: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that a failed move still raises and cleans up if there is no backup."""
    replace = Path.replace

    def refuse_link(_source: Path, _target: Path) -> None:
        raise OSError(errno.ENOTSUP, "not supported")

    def refuse_index(self: Path, target: Path) -> Path:
        if target.suffix == ".tbi":
            raise PermissionError(errno.EACCES, "in use")
        return replace(self, target)

    monkeypatch.setattr(os, "link", refuse_link)
    monkeypatch.setattr(Path, "replace", refuse_index)
    names = contents(old.parent).keys()
    with pytest.raises(PermissionError, match="in use"):
        write(old, BEDS, atomic=True, index=IndexFormat.TBI)

    assert contents(old.parent).keys() == names


def test_a_missing_directory_is_reported_for_the_path(tmp_path: Path) -> None:
    """Test that the error has the path the user gave, not the temporary one, on opening."""
    path = tmp_path / "missing" / "test.bed.gz"
    with pytest.raises(FileNotFoundError) as error:
        _ = BedWriter.from_path[Bed3](path, atomic=True)
    assert error.value.filename == str(path)


def test_a_writer_never_closed_leaves_the_file_as_it_was(old: Path) -> None:
    """Test that garbage collecting an open writer deletes its temporary files."""
    before = contents(old.parent)
    writer = BedWriter.from_path[Bed3](old, atomic=True, index=IndexFormat.TBI)
    writer.write(BEDS[0])
    del writer
    _ = gc.collect()

    assert contents(old.parent) == before


@POSIX
def test_a_replaced_file_keeps_its_permissions(old: Path) -> None:
    """Test that replaced files keep their permissions and new files get the default ones."""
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
    """Test that a read-only file is not replaced, even though a move would allow it."""
    old.chmod(0o440)
    before = contents(old.parent)
    with pytest.raises(PermissionError) as error:
        _ = BedWriter.from_path[Bed3](old, atomic=True)

    assert error.value.filename == str(old)
    assert contents(old.parent) == before


@POSIX
def test_the_target_of_a_symbolic_link_is_replaced(tmp_path: Path) -> None:
    """Test that the link survives and that the index is written next to it."""
    target = tmp_path / "data" / "target.bed.gz"
    target.parent.mkdir()
    link = tmp_path / "link.bed.gz"
    link.symlink_to(target)
    write(link, BEDS, atomic=True, index=IndexFormat.TBI)

    assert link.is_symlink()
    assert [p.name for p in target.parent.iterdir()] == [target.name]
    with IndexedReader(link) as reader:
        assert list(reader.query("chr2", 0, 1)) == ["chr2\t0\t2"]


def stream(fifo: Path) -> tuple[Thread, list[bytes]]:
    """Create a FIFO and read it in a thread, which adds the bytes to the list when it finishes."""
    os.mkfifo(fifo)
    streamed: list[bytes] = []
    thread = Thread(target=lambda: streamed.append(fifo.read_bytes()), daemon=True)
    thread.start()
    return thread, streamed


@POSIX
@pytest.mark.parametrize("fails", [True, False])
def test_a_fifo_is_written_in_place_and_its_index_atomically(fails: bool, tmp_path: Path) -> None:
    """Test that the index of a FIFO is only replaced if the `with` block succeeds."""
    fifo = tmp_path / "stream.bed.gz"
    index_path = tmp_path / "stream.tbi"
    _ = index_path.write_bytes(b"old")
    thread, streamed = stream(fifo)
    writer = BedWriter.from_path[Bed3](
        fifo, atomic=True, index=IndexFormat.TBI, index_path=index_path
    )
    with pytest.raises(RunError) if fails else nullcontext(), writer:
        writer.write_all(BEDS)
        assert index_path.read_bytes() == b"old"
        if fails:
            raise RunError
    thread.join(timeout=30)

    assert (index_path.read_bytes() == b"old") == fails
    assert gzip.decompress(streamed[0]) == b"chr1\t1\t5\nchr1\t3\t9\nchr2\t0\t2\n"
    assert {p.name for p in tmp_path.iterdir()} == {fifo.name, index_path.name}


@POSIX
def test_a_fifo_gets_no_pending_header_after_an_error(tmp_path: Path) -> None:
    """Test that no header is written to a FIFO if the `with` block raises."""
    fifo = tmp_path / "stream.bed.gz"
    thread, streamed = stream(fifo)
    with pytest.raises(RunError), BedWriter.from_path[Bed3](fifo, atomic=True, header=True):
        raise RunError
    thread.join(timeout=30)

    assert gzip.decompress(streamed[0]) == b""


@POSIX
def test_a_fifo_is_not_indexed_beside_itself(tmp_path: Path) -> None:
    """Test that indexing a FIFO without an index path raises and creates no files."""
    fifo = tmp_path / "stream.bed.gz"
    os.mkfifo(fifo)
    read_end = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)
    try:
        with pytest.raises(ValueError, match="index_path"):
            _ = BedWriter.from_path[Bed3](fifo, atomic=True, index=IndexFormat.TBI)
    finally:
        os.close(read_end)
    assert list(tmp_path.iterdir()) == [fifo]


@POSIX
def test_an_index_path_that_is_a_fifo_is_written_in_place(tmp_path: Path) -> None:
    """Test that the BED file is still written atomically if its index goes to a FIFO."""
    path = tmp_path / "test.bed.gz"
    fifo = tmp_path / "index.tbi"
    thread, streamed = stream(fifo)
    write(path, BEDS, atomic=True, index=IndexFormat.TBI, index_path=fifo)
    thread.join(timeout=30)

    assert fifo.is_fifo()
    assert {p.name for p in tmp_path.iterdir()} == {path.name, fifo.name}
    saved = tmp_path / "saved.tbi"
    _ = saved.write_bytes(streamed[0])
    with IndexedReader(path, index_path=saved) as reader:
        assert list(reader.query("chr2", 0, 1)) == ["chr2\t0\t2"]


def run_script(body: str, path: Path, stdout: BinaryIO | None = None) -> int:
    """Run a script in a new Python process and return its exit code."""
    script = f"""
import os
import sys

from bedspec import Bed3
from bedspec import BedWriter

path = sys.argv[1]
{textwrap.dedent(body)}
"""
    command = [sys.executable, "-c", script, str(path)]
    return subprocess.run(command, timeout=60, check=False, stdout=stdout).returncode


@POSIX
def test_a_symbolic_link_to_standard_output_is_written_in_place(tmp_path: Path) -> None:
    """Test that a link to `/dev/stdout` works when standard output is redirected to a file."""
    link = tmp_path / "out.bed.gz"
    link.symlink_to("/dev/stdout")
    captured = tmp_path / "captured"
    with captured.open("wb") as stdout:
        code = run_script(
            """
            with BedWriter.from_path[Bed3](path, atomic=True) as writer:
                writer.write(Bed3("chr1", start=1, end=5))
            """,
            link,
            stdout=stdout,
        )
        assert code == 0
        assert os.fstat(stdout.fileno()).st_ino == captured.stat().st_ino

    assert gzip.decompress(captured.read_bytes()) == b"chr1\t1\t5\n"


@POSIX
@pytest.mark.parametrize("fails", [True, False])
def test_the_index_beside_a_link_to_standard_output_is_atomic(fails: bool, tmp_path: Path) -> None:
    """Test that the index is only replaced on success, though the BED file is written directly."""
    link = tmp_path / "out.bed.gz"
    link.symlink_to("/dev/stdout")
    index_path = tmp_path / "out.bed.gz.tbi"
    _ = index_path.write_bytes(b"old")
    with (tmp_path / "captured").open("wb") as stdout:
        code = run_script(
            f"""
            from pybgzf import IndexFormat

            with BedWriter.from_path[Bed3](path, atomic=True, index=IndexFormat.TBI) as writer:
                writer.write(Bed3("chr1", start=1, end=5))
                if {fails}:
                    sys.exit(3)
            """,
            link,
            stdout=stdout,
        )

    assert code == (3 if fails else 0)
    assert (index_path.read_bytes() == b"old") == fails
    assert {p.name for p in tmp_path.iterdir()} == {link.name, index_path.name, "captured"}


def test_a_program_that_exits_early_leaves_the_file_as_it_was(old: Path) -> None:
    """Test that exiting with a writer still open deletes its temporary files."""
    before = contents(old.parent)
    code = run_script(
        """
        from pybgzf import IndexFormat

        writer = BedWriter.from_path[Bed3](path, atomic=True, index=IndexFormat.TBI)
        writer.write(Bed3("chr1", start=1, end=5))
        sys.exit(3)
        """,
        old,
    )

    assert code == 3
    assert contents(old.parent) == before


@POSIX
def test_a_forked_child_that_raises_leaves_the_files_of_its_parent_alone(tmp_path: Path) -> None:
    """Test that the parent can finish its file after a forked child raises."""
    path = tmp_path / "test.bed.gz"
    code = run_script(
        """
        child = None
        try:
            with BedWriter.from_path[Bed3](path, atomic=True) as writer:
                writer.write(Bed3("chr1", start=1, end=5))
                child = os.fork()
                if child == 0:
                    raise RuntimeError
                _ = os.waitpid(child, 0)
                writer.write(Bed3("chr1", start=3, end=9))
        finally:
            if child == 0:
                os._exit(0)
        """,
        path,
    )

    assert code == 0
    assert [p.name for p in tmp_path.iterdir()] == [path.name]
    assert list(BedReader.from_path[Bed3](path)) == BEDS[:2]


@POSIX
def test_a_forked_child_may_close_the_writer_of_its_parent(tmp_path: Path) -> None:
    """Test that a forked child can write and close the file, and the parent leaves it alone."""
    path = tmp_path / "test.bed.gz"
    code = run_script(
        """
        writer = BedWriter.from_path[Bed3](path, atomic=True)
        child = os.fork()
        if child == 0:
            writer.write(Bed3("chr1", start=1, end=5))
            writer.close()
            os._exit(0)
        _, status = os.waitpid(child, 0)
        sys.exit(os.waitstatus_to_exitcode(status))
        """,
        path,
    )

    assert code == 0
    assert [p.name for p in tmp_path.iterdir()] == [path.name]
    assert list(BedReader.from_path[Bed3](path)) == BEDS[:1]
