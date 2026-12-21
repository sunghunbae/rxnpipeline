# Copyright 2026 Sung-Hun Bae
# SPDX-License-Identifier: Apache-2.0
#
# Part of rxnpipeline, an add-on to smartreact (https://github.com/MolecularAI/smartreact).
# See NOTICE.
"""Internal helpers shared by the rxnpipeline modules (output paths, process pools)."""

from __future__ import annotations

import logging
import multiprocessing
import os
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from pathlib import Path
from typing import TypeVar

logger = logging.getLogger(__name__)

T = TypeVar("T")
R = TypeVar("R")


def _prepare_output(path: str | Path) -> Path:
    """Resolve *path* to an absolute file path and create its parent folder.

    A relative path is resolved against the current working directory and a
    warning is logged, because that location is rarely the intended one.
    """
    p = Path(path).expanduser()
    if not p.is_absolute():
        logger.warning("Relative output path %r resolved against the working directory", str(path))
    p = p.resolve()
    if p.is_dir():
        raise IsADirectoryError(f"Output path is a directory, expected a file: {p}")
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def _resolve_n_cores(n_cores: int) -> int:
    """Number of worker processes: ``0`` or ``-1`` means all CPUs, otherwise at least 1."""
    return (os.cpu_count() or 1) if n_cores in (0, -1) else max(1, int(n_cores))


def _task_size(n_items: int, n_workers: int, max_size: int = 500) -> int:
    """Items per task: about 50 progress-bar updates and 4 tasks per worker, at most *max_size*."""
    return max(1, min(max_size, -(-n_items // max(50, 4 * n_workers))))


@contextmanager
def _process_pool(n_workers: int) -> Iterator[ProcessPoolExecutor]:
    """A process pool that is always shut down, cancelling pending tasks on error.

    Raises ``RuntimeError`` when called while a spawn/forkserver worker is
    still importing an unguarded ``__main__`` module, instead of recursively
    starting pools.
    """
    if getattr(multiprocessing.current_process(), "_inheriting", False):
        raise RuntimeError(
            "rxnpipeline attempted to start worker processes while a worker was "
            "still importing the main module. With the 'spawn' or 'forkserver' "
            "start method, protect the entry point of scripts that use "
            'parallel processing with `if __name__ == "__main__":`.'
        )
    pool = ProcessPoolExecutor(max_workers=n_workers)
    try:
        yield pool
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def _map_in_order(fn: Callable[[T], R], tasks: Sequence[T], n_workers: int) -> Iterator[R]:
    """Yield ``fn(task)`` for every task, in task order.

    Runs in this process when *n_workers* is 1 or there is a single task,
    otherwise in a process pool of ``min(n_workers, len(tasks))`` workers.
    Each task is sent to one worker only, so keep tasks small.
    """
    if n_workers <= 1 or len(tasks) < 2:
        for task in tasks:
            yield fn(task)
        return
    with _process_pool(min(n_workers, len(tasks))) as pool:
        yield from pool.map(fn, tasks)
