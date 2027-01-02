"""Scoped thread limits for Numba, native libraries, file access and Zarr."""

from __future__ import annotations

from concurrent.futures import Executor, Future, ThreadPoolExecutor, wait
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from threading import Lock
from typing import Generator

from threadpoolctl import threadpool_limits
from zarr import config as zarr_config

from massflow.concurrency.numba_bridge import apply_mask, restore_mask

_IO_EXECUTOR: ContextVar[ThreadPoolExecutor | None] = ContextVar("massflow_io_executor", default=None)


def get_io_executor() -> ThreadPoolExecutor | None:
    """Return the calling phase's shared IO pool without transferring ownership."""
    return _IO_EXECUTOR.get()


class _BorrowedExecutor(Executor):
    """Track this borrower's leaf tasks so resources outlive pending IO."""

    def __init__(self, executor: ThreadPoolExecutor) -> None:
        self._executor = executor
        self._pending: set[Future] = set()
        self._lock = Lock()

    def submit(self, fn, /, *args, **kwargs):
        future = self._executor.submit(fn, *args, **kwargs)
        with self._lock:
            self._pending.add(future)
        future.add_done_callback(self._discard)
        return future

    def _discard(self, future: Future) -> None:
        with self._lock:
            self._pending.discard(future)

    def drain(self) -> None:
        with self._lock:
            pending = tuple(self._pending)
        wait(pending)


@contextmanager
def io_executor(*, max_workers: int, thread_name_prefix: str = "") -> Generator[Executor, None, None]:
    """Borrow the phase pool for leaf IO, waiting for this scope's tasks on exit.

    Coordinators that synchronously wait for Zarr or other futures must stay
    outside this pool. Uncontrolled callers retain their own executor.
    """
    shared = get_io_executor()
    if shared is None:
        with ThreadPoolExecutor(max_workers=max_workers, thread_name_prefix=thread_name_prefix) as executor:
            yield executor
    else:
        borrowed = _BorrowedExecutor(shared)
        try:
            yield borrowed
        finally:
            borrowed.drain()


@contextmanager
def runtime_limits(
    allocations: dict[str, int],
    *,
    bounded: bool,
    sequential: bool = False,
) -> Generator[None, None, None]:
    """Limit the threads of one phase and restore the previous settings afterwards."""
    with ExitStack() as stack:
        compute = allocations.get("compute", 1 if bounded else None)
        if compute is not None:
            previous_mask = apply_mask(compute)
            stack.callback(restore_mask, previous_mask)
        if bounded or "openmp" in allocations:
            stack.enter_context(
                threadpool_limits(limits={"blas": 1, "openmp": allocations.get("openmp", 1)})
            )
        if bounded or "io_read" in allocations or "io_write" in allocations:
            shares = [allocations[pool] for pool in ("io_read", "io_write") if pool in allocations]
            workers = max(shares, default=1) if sequential else sum(shares) or 1
            executor = stack.enter_context(
                ThreadPoolExecutor(max_workers=workers, thread_name_prefix="massflow-io")
            )
            token = _IO_EXECUTOR.set(executor)
            stack.callback(_IO_EXECUTOR.reset, token)
            # Zarr has threads of its own and applies this limit to each call, so a phase
            # that reads and writes Zarr at the same time can reach twice this number.
            stack.enter_context(zarr_config.set({"async.concurrency": workers}))
        yield
