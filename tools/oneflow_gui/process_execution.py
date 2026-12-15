"""Shared lifecycle for streaming and supervising an isolated subprocess."""

from __future__ import annotations

import queue
import subprocess
import threading
from dataclasses import dataclass
from typing import Callable

from .process_control import (
    attach_process_job,
    close_process_job,
    terminate_and_reap,
    terminate_process_descendants,
    terminate_process_group,
)


@dataclass(frozen=True, slots=True)
class ProcessExecution:
    """Transport-neutral result of one supervised process."""

    return_code: int
    cancelled: bool


def _cleanup_process_tree(
    process: subprocess.Popen[object],
    *,
    job_attached: bool,
) -> bool:
    """Release platform ownership and stop descendants after the root exits."""
    # Job Object closure is the primary Windows ownership mechanism. The
    # descendant sweep is a fallback for restricted/nested Job environments.
    # POSIX groups need their own sweep because descendants can outlive the
    # group leader while retaining the stdout pipe.
    job_closed = close_process_job(process) if job_attached else False
    terminate_process_descendants(process.pid)
    terminate_process_group(process.pid)
    return job_closed


def execute_process(
    process: subprocess.Popen[object],
    *,
    on_output: Callable[[str], None],
    is_cancelled: Callable[[], bool],
    on_cancel: Callable[[], None] | None = None,
) -> ProcessExecution:
    """Stream output and guarantee process-tree cleanup on every exit path.

    The caller owns Popen creation and its platform-specific creation options.
    This service owns Job Object attachment, output draining, cancellation,
    descendant cleanup, direct-child reaping, and reader-thread lifetime.
    """
    job_attached = False
    job_closed = False
    output_queue: queue.Queue[str | None] = queue.Queue()
    reader: threading.Thread | None = None
    reader_started = False
    cancellation_requested = False
    tree_cleaned = False

    def read_output() -> None:
        assert process.stdout is not None
        try:
            for line in process.stdout:
                output_queue.put(line.rstrip("\r\n"))
        finally:
            # Always wake the consumer, even if closing the pipe itself fails.
            try:
                process.stdout.close()
            finally:
                output_queue.put(None)

    try:
        # Attachment is fallible (notably in nested Windows Job environments),
        # so it must be inside the same cleanup boundary as all later work.
        job_attached = attach_process_job(process)
        reader = threading.Thread(
            target=read_output,
            name=f"oneflow-output-{process.pid}",
            daemon=True,
        )
        reader.start()
        reader_started = True
        reader_finished = False

        while process.poll() is None or not reader_finished:
            if process.poll() is not None and not tree_cleaned:
                job_closed = _cleanup_process_tree(
                    process, job_attached=job_attached
                )
                tree_cleaned = True

            if not cancellation_requested and is_cancelled() and process.poll() is None:
                cancellation_requested = True
                if on_cancel is not None:
                    on_cancel()
                terminate_and_reap(process)
                if not tree_cleaned:
                    job_closed = _cleanup_process_tree(
                        process, job_attached=job_attached
                    )
                    tree_cleaned = True

            try:
                line = output_queue.get(timeout=0.1)
            except queue.Empty:
                continue
            if line is None:
                reader_finished = True
            else:
                on_output(line)

        # The loop can finish because the reader reached EOF before poll()
        # observed the root exit. Cleanup is a postcondition, not merely a
        # polling-loop side effect: every successful return must sweep the tree.
        if not tree_cleaned:
            job_closed = _cleanup_process_tree(
                process, job_attached=job_attached
            )
            tree_cleaned = True

        # The sentinel is queued only after the reader closes stdout; join
        # without a timeout so the executor never returns with a live reader.
        reader.join()
        return ProcessExecution(
            return_code=process.returncode,
            cancelled=cancellation_requested,
        )
    except BaseException:
        # A callback or attachment failure must not strand the direct child.
        # A descendant may still own the inherited pipe after the root exits.
        try:
            if process.poll() is None:
                terminate_and_reap(process)
        finally:
            if not tree_cleaned:
                job_closed = _cleanup_process_tree(
                    process, job_attached=job_attached
                )
                tree_cleaned = True
            if reader_started and reader is not None:
                reader.join()
            elif process.stdout is not None:
                # No reader owns this pipe yet (e.g. attachment/thread-start
                # failure); close the parent's handle after stopping the child.
                process.stdout.close()
        raise
    finally:
        # Retry only a failed close; successful ownership release is not repeated.
        if job_attached and not job_closed:
            close_process_job(process)
