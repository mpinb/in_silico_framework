import multiprocessing
import os
import sqlite3
import threading

import fasteners
import pytest

import data_base.sqlite_backend.sqlite_backend as sqlite_backend
from data_base.distributed_lock import InterProcessLockNoWritePermission
from data_base.sqlite_backend.cloudsqlitedict import SqliteDict, SqliteMultithread
from data_base.sqlite_backend.sqlite_backend import SQLiteBackend

SPAWN = multiprocessing.get_context("spawn")
N_PROCESSES = 4
N_INCREMENTS = 100
OPERATIONS = pytest.mark.parametrize("operation", [
    lambda backend: backend["a"],
    lambda backend: backend.__setitem__("b", 2),
    lambda backend: backend.__delitem__("a"),
    lambda backend: backend.keys(),
], ids=["get", "set", "delete", "keys"])


def _increment_counter(directory, barrier):
    counter_path = os.path.join(directory, "counter")
    barrier.wait()
    for _ in range(N_INCREMENTS):
        lock = InterProcessLockNoWritePermission(os.path.join(directory, "counter.lock"))
        lock.acquire()
        with open(counter_path, "r", encoding="utf-8") as f:
            value = int(f.read())
        with open(counter_path, "w", encoding="utf-8") as f:
            f.write(str(value + 1))
        lock.release()


def _try_lock(path, result):
    result.put(fasteners.InterProcessLock(path).acquire(blocking=False))


def _other_process_can_lock(path):
    # POSIX file locks never conflict within one process, so this must be checked from another one
    result = SPAWN.Queue()
    process = SPAWN.Process(target=_try_lock, args=(path, result))
    process.start()
    acquired = result.get(timeout=60)
    process.join()
    return acquired


def _raise_open_error(*args, **kwargs):
    raise RuntimeError("open failed")


@pytest.fixture
def backend(tmp_path):
    backend = SQLiteBackend(str(tmp_path / "register.db"))
    backend["a"] = 1
    return backend


def test_missing_lock_file_still_excludes_other_processes(tmp_path):
    (tmp_path / "counter").write_text("0", encoding="utf-8")
    barrier = SPAWN.Barrier(N_PROCESSES)
    processes = [
        SPAWN.Process(target=_increment_counter, args=(str(tmp_path), barrier))
        for _ in range(N_PROCESSES)
    ]
    for process in processes:
        process.start()
    for process in processes:
        process.join()
    assert [process.exitcode for process in processes] == [0] * N_PROCESSES
    assert int((tmp_path / "counter").read_text(encoding="utf-8")) == N_PROCESSES * N_INCREMENTS


@pytest.mark.skipif(
    not hasattr(os, "geteuid") or os.geteuid() == 0,
    reason="needs enforced POSIX directory permissions")
def test_read_only_directory_is_not_locked(tmp_path):
    tmp_path.chmod(0o555)
    try:
        assert InterProcessLockNoWritePermission(str(tmp_path / "missing.lock")).lock is None
    finally:
        tmp_path.chmod(0o755)


def test_lock_is_held_while_register_is_open(backend):
    sqlitedict = backend._get_sql()
    assert not _other_process_can_lock(backend.path + ".lock")
    backend._close_sql(sqlitedict)
    assert _other_process_can_lock(backend.path + ".lock")


@OPERATIONS
def test_lock_is_released_if_open_fails(backend, monkeypatch, operation):
    with monkeypatch.context() as patch:
        patch.setattr(sqlite_backend, "SqliteDict", _raise_open_error)
        with pytest.raises(RuntimeError, match="open failed"):
            operation(backend)
    assert _other_process_can_lock(backend.path + ".lock")
    assert backend["a"] == 1


def test_lock_is_released_if_close_fails(backend):
    sqlitedict = backend._get_sql()
    close = sqlitedict.close
    sqlitedict.close = _raise_open_error
    with pytest.raises(RuntimeError, match="open failed"):
        backend._close_sql(sqlitedict)
    close()
    assert _other_process_can_lock(backend.path + ".lock")


def test_lock_is_released_if_key_is_missing(backend):
    with pytest.raises(KeyError):
        backend["missing"]
    assert _other_process_can_lock(backend.path + ".lock")


@pytest.mark.timeout(30)
@OPERATIONS
def test_corrupt_register_raises_and_releases_lock(tmp_path, operation):
    path = tmp_path / "corrupt.db"
    path.write_bytes(b"not a database" * 500)
    with pytest.raises(sqlite3.DatabaseError, match="not a database"):
        operation(SQLiteBackend(str(path)))
    assert _other_process_can_lock(str(path) + ".lock")


@pytest.mark.timeout(30)
@OPERATIONS
def test_unopenable_register_raises_and_releases_lock(tmp_path, operation):
    path = tmp_path / "directory.db"
    path.mkdir()
    with pytest.raises(sqlite3.OperationalError, match="unable to open"):
        operation(SQLiteBackend(str(path)))
    assert _other_process_can_lock(str(path) + ".lock")


@pytest.mark.timeout(60)
def test_busy_register_raises_releases_lock_and_recovers(backend):
    blocker = sqlite3.connect(backend.path, isolation_level=None)
    blocker.execute("BEGIN EXCLUSIVE")
    with pytest.raises(sqlite3.OperationalError, match="locked"):
        backend["b"] = 2
    assert _other_process_can_lock(backend.path + ".lock")
    blocker.execute("ROLLBACK")
    blocker.close()
    backend["b"] = 2
    assert backend["b"] == 2


@pytest.mark.timeout(30)
def test_connection_failing_mid_session_keeps_raising(tmp_path):
    sqlitedict = SqliteDict(str(tmp_path / "session.db"), autocommit=True)
    sqlitedict["a"] = 1
    malformed_request = ()
    sqlitedict.conn.reqs.put(malformed_request)
    for _ in range(3):
        with pytest.raises(ValueError):
            sqlitedict["a"]
    with pytest.raises(ValueError):
        sqlitedict.close()


@pytest.mark.timeout(60)
def test_failed_connections_do_not_leak_threads(tmp_path):
    threads_before = set(threading.enumerate())
    for _ in range(20):
        with pytest.raises(sqlite3.OperationalError):
            SqliteDict(str(tmp_path), autocommit=True)
    for thread in set(threading.enumerate()) - threads_before:
        if isinstance(thread, SqliteMultithread):
            thread.join(timeout=5)
            assert not thread.is_alive()
