"""Process-wide admission and worker budgets for MassFlow execution phases."""

from __future__ import annotations

import os
from asyncio import Task, current_task
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from enum import Enum
from threading import RLock, get_ident, local
from typing import Generator, Mapping, TypedDict, overload

from massflow.concurrency.capacity import get_logical_cpu_count
from massflow.tools.logger import get_logger

logger = get_logger("massflow.concurrency.controller")
POOL_KEYS = ("compute", "io_read", "io_write", "openmp")
_PHASE_RATIOS: dict[str, dict[str, float]] = {
    "preprocess_pipeline": {"io_read": 0.1, "compute": 1.0, "io_write": 0.1},
    "dataset_task": {"compute": 0.8, "io_read": 0.2},
    "io_transfer": {"io_read": 0.2, "io_write": 0.8},
    "io_read": {"io_read": 1.0},
    "compute": {"compute": 1.0},
    "umap": {"compute": 1.0},
    "kmeans": {"openmp": 1.0},
}
_BUDGET_ENV_VAR = "MASSFLOW_BUDGET"


class _Unset(Enum):
    VALUE = "unset"


class Status(TypedDict):
    """Configuration and the calling context's effective phase allocation."""

    budget: int | None
    pool_overrides: dict[str, int]
    phase: str | None
    allocations: dict[str, int]
    effective_budget: int | None
    sequential: bool


@dataclass(frozen=True)
class _Phase:
    name: str
    allocations: dict[str, int]
    bounded: bool
    owner: int
    task: Task | None
    budget: int | None
    sequential: bool


@dataclass
class _Configuration:
    budget: int | None = None
    overrides: dict[str, int] = field(default_factory=dict)
    running: int = 0


_STATE_LOCK = RLock()
_RUN_LOCK = RLock()
_ACTIVE: ContextVar[_Phase | None] = ContextVar("massflow_phase", default=None)
_THREAD_PHASE = local()


def _read_initial_budget() -> int:
    """Use an environment override or fall back to detected CPU capacity."""
    raw = os.environ.get(_BUDGET_ENV_VAR)
    if raw:
        try:
            value = int(raw)
            if value < 1:
                raise ValueError
        except ValueError:
            logger.warning("Ignoring invalid %s=%r; must be a positive integer.", _BUDGET_ENV_VAR, raw)
        else:
            return value
    return get_logical_cpu_count()


_CONFIG = _Configuration(budget=_read_initial_budget())


# ---------------------------------------------------------------------------
# Budget configuration and allocation
# ---------------------------------------------------------------------------


def _validate_workers(value: int) -> None:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError("workers must be an integer")
    if value < 1:
        raise ValueError("workers must be >= 1")


def _compute_allocations(phase_name: str, budget: int) -> dict[str, int]:
    """Scale each pool independently from the effective CPU budget."""
    return {
        pool: max(1, int(budget * min(ratio, 1.0)))
        for pool, ratio in _PHASE_RATIOS[phase_name].items()
    }


def set_budget(
    budget: int | None | _Unset = _Unset.VALUE,
    *,
    pools: Mapping[str, int | None] | None = None,
) -> Status:
    """Set the worker allocation base. Omit it to keep it or pass None to disable it.

    Pool and per-call overrides are caps on the phase allocation. Configuration
    cannot change during execution: existing pools and masks cannot be resized
    atomically. Apply changes between runs instead.
    """
    if budget is not None and budget is not _Unset.VALUE:
        _validate_workers(budget)
    updates = {} if pools is None else pools
    for pool, value in updates.items():
        if pool not in POOL_KEYS:
            raise ValueError(f"Unknown pool key: {pool!r}")
        if value is not None:
            _validate_workers(value)
    with _STATE_LOCK:
        if _CONFIG.running:
            raise RuntimeError("Cannot change concurrency configuration during an active phase.")
        if budget is not _Unset.VALUE:
            _CONFIG.budget = budget
            if budget is None:
                _CONFIG.overrides.clear()
        for pool, value in updates.items():
            if value is None:
                _CONFIG.overrides.pop(pool, None)
            else:
                _CONFIG.overrides[pool] = value
    return get_status()


def get_status() -> Status:
    """Return a copy of the configuration and this context's active phase."""
    active = _ACTIVE.get()
    with _STATE_LOCK:
        return {
            "budget": _CONFIG.budget,
            "pool_overrides": dict(_CONFIG.overrides),
            "phase": active.name if active else None,
            "allocations": dict(active.allocations) if active else {},
            "effective_budget": get_effective_budget(),
            "sequential": runs_sequentially(),
        }


def get_effective_budget() -> int | None:
    """Return the allocation base after applying the available CPU limit."""
    active = _ACTIVE.get()
    if active is not None:
        return active.budget
    with _STATE_LOCK:
        budget = _CONFIG.budget
    return None if budget is None else min(budget, get_logical_cpu_count())


def runs_sequentially() -> bool:
    """Whether this phase reuses workers across its stages instead of overlapping them."""
    active = _ACTIVE.get()
    return active.sequential if active is not None else False


@overload
def get_allocation(pool: str, default: int) -> int: ...


@overload
def get_allocation(pool: str, default: None = None) -> int | None: ...


def get_allocation(pool: str, default: int | None = None) -> int | None:
    """Resolve a pool cap; inactive pools in a phase run sequentially."""
    if pool not in POOL_KEYS:
        raise ValueError(f"Unknown pool key: {pool!r}")
    active = _ACTIVE.get()
    if active is not None:
        # UMAP reads before computing, using one IO worker; other incidental
        # library pools must not introduce another independently sized pool.
        return active.allocations.get(pool, 1 if active.bounded else default)
    with _STATE_LOCK:
        budget = _CONFIG.budget
        override = _CONFIG.overrides.get(pool)
    if budget is not None:
        limit = min(budget, get_logical_cpu_count())
        return min(override, limit) if override is not None else limit
    return override if override is not None else default


def resolve_workers(pool: str, requested: int | None, *, default: int) -> int:
    """Resolve an API parameter without allowing it to exceed a pool cap."""
    if requested is not None:
        _validate_workers(requested)
    cap = get_allocation(pool)
    if cap is None:
        return default if requested is None else requested
    return cap if requested is None else min(requested, cap)


# ---------------------------------------------------------------------------
# Phase admission and runtime configuration
# ---------------------------------------------------------------------------


def _current_async_task() -> Task | None:
    try:
        return current_task()
    except RuntimeError:  # No running event loop in a synchronous caller.
        return None


@contextmanager
def phase(
    name: str,
    *,
    pools: Mapping[str, int | None] | None = None,
) -> Generator[dict[str, int], None, None]:
    """Run one phase at a time in this process, with the workers assigned to it.

    Another thread that wants to enter a phase waits until the running one has
    finished, also without a budget: overlapping Numba kernels can abort the
    process. Internal worker threads receive a copy_context() snapshot and read
    their allocation without acquiring the admission lock. A nested phase in the
    owner context replaces the allocations until it ends.
    """
    if name not in _PHASE_RATIOS:
        raise ValueError(f"Unknown phase: {name!r}")
    overrides = {} if pools is None else pools
    for pool, value in overrides.items():
        if pool not in POOL_KEYS:
            raise ValueError(f"Unknown pool key: {pool!r}")
        if value is not None:
            _validate_workers(value)

    active = _ACTIVE.get()
    if active is not None and active.owner != get_ident():
        raise RuntimeError(
            "Worker threads must use their inherited phase; only its owner can enter a nested phase."
        )
    task = _current_async_task()
    owner_phase = getattr(_THREAD_PHASE, "active", None)
    if owner_phase is not None and (owner_phase is not active or owner_phase.task is not task):
        raise RuntimeError("Cannot overlap phases in different contexts on the same thread.")

    if not _RUN_LOCK.acquire(blocking=False):
        logger.info("Waiting for another MassFlow run in this process before starting '%s'.", name)
        _RUN_LOCK.acquire()
    try:
        with _STATE_LOCK:
            budget = _CONFIG.budget
            configured = dict(_CONFIG.overrides)
            _CONFIG.running += 1
        try:
            effective_budget = None if budget is None else min(budget, get_logical_cpu_count())
            current = _Phase(
                name,
                _resolve_phase_allocations(name, effective_budget, configured, overrides),
                bounded=budget is not None,
                owner=get_ident(),
                task=task,
                budget=effective_budget,
                sequential=effective_budget is not None
                and effective_budget < len(_PHASE_RATIOS[name]),
            )
            token = _ACTIVE.set(current)
            _THREAD_PHASE.active = current
            try:
                # Imported lazily: the runtime bridge queries this controller.
                # pylint: disable-next=import-outside-toplevel
                from massflow.concurrency.runtime import runtime_limits

                with runtime_limits(
                    current.allocations, bounded=current.bounded, sequential=current.sequential
                ):
                    yield dict(current.allocations)
            finally:
                _THREAD_PHASE.active = owner_phase
                _ACTIVE.reset(token)
        finally:
            with _STATE_LOCK:
                _CONFIG.running -= 1
    finally:
        _RUN_LOCK.release()


def _resolve_phase_allocations(
    name: str,
    budget: int | None,
    configured: dict[str, int],
    overrides: Mapping[str, int | None],
) -> dict[str, int]:
    requested = configured | {pool: value for pool, value in overrides.items() if value is not None}
    if budget is None:
        return requested
    allocations = _compute_allocations(name, budget)
    for pool, value in requested.items():
        if pool in allocations:
            allocations[pool] = min(allocations[pool], value)
    return allocations
