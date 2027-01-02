"""AI assistant command for PyMOL.

Usage:
    claude <natural language instruction>
    codex <natural language instruction>

Examples:
    claude colour resid 10 red
    codex show the protein at transparency 0.5
"""

from __future__ import annotations

import json
import queue
import subprocess
import tempfile
import threading
import traceback
from collections import deque
from itertools import count
from pathlib import Path

from pymol import cmd

from .ai_backends import AI_MAX_RESPONSE_CHARS, AI_TIMEOUT_SEC, _request_ai_response
from .ai_sandbox import _execute_blocks, _extract_code, _has_executable_content

SUPPORTED_AI_TYPES = {"claude", "codex"}
AI_MAX_ATTEMPTS = 5
AI_MAX_JOBS = 100
AI_HISTORY_MAX_ENTRIES = 10
AI_HISTORY_MAX_BYTES = 24 * 1024
AI_JOB_COUNTER = count(1)
AI_JOBS: dict[int, dict[str, object]] = {}
AI_HISTORY: deque[dict[str, object]] = deque()
AI_JOB_QUEUE: queue.Queue[int] = queue.Queue()
AI_JOBS_LOCK = threading.Lock()
AI_WORKER: threading.Thread | None = None


class _AIResponseFeedbackError(RuntimeError):
    """Retryable error that should be fed back to the AI."""

    def __init__(self, message: str, response: str) -> None:
        super().__init__(message)
        self.response = response


def _capture_scene_png(image_path: Path) -> None:
    """Capture the current viewport using the PyMOL `png` command."""
    viewport = tuple(cmd.get_viewport())
    try:
        cmd.refresh()
        cmd.png(str(image_path), ray=0, quiet=1)
    finally:
        if len(viewport) == 2:
            cmd.viewport(int(viewport[0]), int(viewport[1]))
        cmd.refresh()

    if not image_path.exists():
        raise RuntimeError(f"failed to save screenshot to {image_path}")


def _get_scene_context() -> str:
    """Collect compact PyMOL scene metadata for the AI prompt."""
    objects = cmd.get_object_list("all")
    names = cmd.get_names("all")
    enabled_objects = cmd.get_names("objects", enabled_only=1)

    lines = [
        f"Loaded objects: {objects}",
        f"Enabled objects: {enabled_objects}",
        f"All named selections/objects: {names}",
    ]

    for obj in objects[:3]:
        residues: list[tuple[str, str, str]] = []
        cmd.iterate_state(
            1,
            f"({obj}) and name CA",
            "residues.append((resi, resn, chain))",
            space={"residues": residues},
        )
        if not residues:
            continue

        summary = ", ".join(
            f"{chain or '-'}:{resn}{resi}" for resi, resn, chain in residues[:10]
        )
        if len(residues) > 10:
            summary += f" ... ({len(residues)} residues total)"
        lines.append(f"{obj} residues: {summary}")

    return "\n".join(lines)


def _format_history(history: list[dict[str, object]]) -> str:
    if not history:
        return "(no previous AI turns in this PyMOL session)"
    turns = []
    for index, entry in enumerate(history, start=1):
        turns.append(
            f"Turn {index} [{entry.get('backend', '?')}, "
            f"{entry.get('outcome', 'unknown')}]\n"
            f"User: {entry.get('instruction', '')}\n"
            f"Assistant: {entry.get('response', '')}"
        )
    return "\n\n".join(turns)


def _build_prompt(
    instruction: str,
    scene_context: str,
    image_path: Path,
    history: list[dict[str, object]] | None = None,
) -> str:
    """Build the prompt sent to the local AI CLI."""
    session_history = _format_history(history or [])
    return f"""You are a PyMOL expert assistant.

The user is controlling a live PyMOL session. A PNG screenshot of the current viewport is attached.
The screenshot file name is `{image_path.name}`.

Current PyMOL scene metadata:
{scene_context}

Completed AI turns from this same PyMOL session, shared across backends:
--- history start ---
{session_history}
--- history end ---

Current user request:
{instruction}

Use the completed turns when they clarify references such as "previous", "it", or "again".
The live scene metadata and screenshot are authoritative if they differ from history.
Return only executable PyMOL commands or Python code for PyMOL.

Rules:
- No explanation, no prose, no markdown outside code fences.
- Prefer PyMOL commands when simple enough.
- If you return Python, use a single ```python fenced block and call `cmd.*`.
- If you return PyMOL commands, use a single ```pymol fenced block.
- Keep the output minimal and directly executable in the current session.
- Do not import modules or use shell, script-loading, or Python-evaluation commands.
"""


def _build_feedback_prompt(
    instruction: str,
    scene_context: str,
    image_path: Path,
    previous_response: str,
    error_message: str,
    attempt: int,
    history: list[dict[str, object]] | None = None,
) -> str:
    """Build a retry prompt that includes execution feedback."""
    base_prompt = _build_prompt(instruction, scene_context, image_path, history)
    return f"""{base_prompt}

The previous response did not succeed in the live PyMOL session.
This is retry attempt {attempt} of {AI_MAX_ATTEMPTS}.

Previous response:
```text
{previous_response}
```

Feedback from the failed attempt:
{error_message}

Return a corrected full replacement response that completes the original request
in the current session.

Additional rules:
- Do not repeat the same failing code unchanged.
- Assume the previous attempt may have partially modified the scene.
- Return only executable code, exactly as in the original rules.
"""


def _normalize_bool_arg(value: object, default: bool = True) -> bool:
    if value is None:
        return default

    normalized = str(value).strip().lower()
    if normalized in {"1", "true", "yes", "on"}:
        return True
    if normalized in {"0", "false", "no", "off"}:
        return False
    return default


def _capture_ai_context() -> tuple[Path, str]:
    image_dir = Path(tempfile.mkdtemp(prefix="pymol-ai-"))
    image_path = image_dir / "pymol_scene.png"
    _capture_scene_png(image_path)
    return image_path, _get_scene_context()


def _cleanup_ai_context(image_path: Path) -> None:
    try:
        image_path.unlink(missing_ok=True)
        image_path.parent.rmdir()
    except OSError:
        pass


def _register_ai_job(job_id: int, ai_type: str, instruction: str) -> threading.Event:
    event = threading.Event()
    with AI_JOBS_LOCK:
        terminal = {"done", "error"}
        while len(AI_JOBS) >= AI_MAX_JOBS:
            removable = next(
                (
                    identifier
                    for identifier, job in AI_JOBS.items()
                    if job.get("status") in terminal
                ),
                None,
            )
            if removable is None:
                break
            AI_JOBS.pop(removable, None)
        AI_JOBS[job_id] = {
            "id": job_id,
            "type": ai_type,
            "instruction": instruction,
            "status": "queued",
            "attempts": 0,
            "max_attempts": AI_MAX_ATTEMPTS,
            "_event": event,
        }
    return event


def _update_ai_job(job_id: int, **updates: object) -> None:
    with AI_JOBS_LOCK:
        job = AI_JOBS.get(job_id)
        if job is not None:
            job.update(updates)


def _snapshot_ai_jobs() -> list[dict[str, object]]:
    with AI_JOBS_LOCK:
        return [
            {key: value for key, value in job.items() if not key.startswith("_")}
            for job in AI_JOBS.values()
        ]


def _snapshot_ai_history() -> list[dict[str, object]]:
    with AI_JOBS_LOCK:
        return [dict(entry) for entry in AI_HISTORY]


def _history_size() -> int:
    return sum(
        len(json.dumps(entry, ensure_ascii=False).encode("utf-8"))
        for entry in AI_HISTORY
    )


def _record_ai_history(job: dict[str, object]) -> None:
    raw_blocks = job.get("executable_blocks", [])
    blocks = []
    if isinstance(raw_blocks, list):
        for block in raw_blocks[:4]:
            if isinstance(block, dict):
                blocks.append(
                    {
                        "language": str(block.get("language", "")),
                        "code": str(block.get("code", ""))[:2000],
                    }
                )
    entry = {
        "job_id": job.get("id"),
        "backend": job.get("type"),
        "instruction": str(job.get("instruction", ""))[:4000],
        "response": str(job.get("response", ""))[:8000],
        "executable_blocks": blocks,
        "outcome": job.get("status", "unknown"),
        "attempts": job.get("attempts", 0),
        "error": str(job.get("error", ""))[:2000] if job.get("error") else None,
    }
    with AI_JOBS_LOCK:
        AI_HISTORY.append(entry)
        while (
            len(AI_HISTORY) > AI_HISTORY_MAX_ENTRIES
            or _history_size() > AI_HISTORY_MAX_BYTES
        ):
            AI_HISTORY.popleft()


def _ai_queue_worker() -> None:
    while True:
        job_id = AI_JOB_QUEUE.get()
        try:
            with AI_JOBS_LOCK:
                job = AI_JOBS.get(job_id)
                if job is None:
                    continue
                ai_type = str(job["type"])
                instruction = str(job["instruction"])
                event = job.get("_event")
            _update_ai_job(job_id, status="running")
            try:
                _run_ai_job(job_id, ai_type, instruction)
            except BaseException as exc:
                _update_ai_job(
                    job_id,
                    status="error",
                    error=f"{type(exc).__name__}: {exc}",
                )
            with AI_JOBS_LOCK:
                completed = dict(AI_JOBS.get(job_id, {}))
            _record_ai_history(completed)
            if isinstance(event, threading.Event):
                event.set()
        finally:
            AI_JOB_QUEUE.task_done()


def _ensure_ai_worker() -> threading.Thread:
    global AI_WORKER
    with AI_JOBS_LOCK:
        if AI_WORKER is None or not AI_WORKER.is_alive():
            AI_WORKER = threading.Thread(
                target=_ai_queue_worker,
                daemon=True,
                name="pymol-ai-queue",
            )
            AI_WORKER.start()
        return AI_WORKER


def _run_ai_job(
    job_id: int,
    ai_type: str,
    instruction: str,
) -> None:
    previous_response = ""
    feedback_error = ""

    for attempt in range(1, AI_MAX_ATTEMPTS + 1):
        image_path: Path | None = None
        try:
            image_path, scene_context = _capture_ai_context()
            history = _snapshot_ai_history()
            prompt = (
                _build_prompt(instruction, scene_context, image_path, history)
                if attempt == 1
                else _build_feedback_prompt(
                    instruction=instruction,
                    scene_context=scene_context,
                    image_path=image_path,
                    previous_response=previous_response,
                    error_message=feedback_error,
                    attempt=attempt,
                    history=history,
                )
            )
            _update_ai_job(
                job_id,
                status="running" if attempt == 1 else "retrying",
                attempts=attempt,
            )
            print(f" [ai:{job_id}] Attempt {attempt}/{AI_MAX_ATTEMPTS}.")

            try:
                response = _request_ai_response(ai_type, prompt, image_path).strip()
            except FileNotFoundError:
                _update_ai_job(
                    job_id,
                    status="error",
                    error=f"'{ai_type}' command not found",
                    attempts=attempt,
                )
                print(
                    f" [ai:{job_id}] Error: '{ai_type}' command not found. "
                    "Make sure it is installed and available in PATH."
                )
                return
            except subprocess.TimeoutExpired:
                _update_ai_job(
                    job_id,
                    status="error",
                    error=f"timeout ({AI_TIMEOUT_SEC}s)",
                    attempts=attempt,
                )
                print(
                    f" [ai:{job_id}] Error: AI command timed out ({AI_TIMEOUT_SEC}s)."
                )
                return
            except RuntimeError as exc:
                _update_ai_job(job_id, status="error", error=str(exc), attempts=attempt)
                print(f" [ai:{job_id}] Error: {exc}")
                return

            if len(response) > AI_MAX_RESPONSE_CHARS:
                raise _AIResponseFeedbackError(
                    "AI response exceeded the size limit.",
                    response[:AI_MAX_RESPONSE_CHARS],
                )
            _update_ai_job(job_id, response=response)
            print(f" [ai:{job_id}] Response received ({len(response)} chars).")

            blocks = [
                (lang, code)
                for lang, code in _extract_code(response)
                if _has_executable_content(lang, code)
            ]
            if not blocks:
                raise _AIResponseFeedbackError(
                    "No executable code found in the AI response. "
                    "Return directly executable PyMOL commands or Python code.",
                    response,
                )

            _update_ai_job(
                job_id,
                status="executing",
                blocks=len(blocks),
                executable_blocks=[
                    {"language": lang, "code": code} for lang, code in blocks
                ],
            )
            print(f" [ai:{job_id}] Executing {len(blocks)} block(s).")
            try:
                _execute_blocks(blocks)
            except Exception as exc:
                error = f"{type(exc).__name__}: {exc}"
                raise _AIResponseFeedbackError(
                    "Applying the previous response failed.\n"
                    f"{error}\n"
                    f"{traceback.format_exc().rstrip()}",
                    response,
                ) from exc

            _update_ai_job(job_id, status="done", attempts=attempt, error=None)
            print(f" [ai:{job_id}] Done on attempt {attempt}.")
            return
        except _AIResponseFeedbackError as exc:
            previous_response = exc.response
            feedback_error = str(exc)
            if attempt >= AI_MAX_ATTEMPTS:
                _update_ai_job(
                    job_id,
                    status="error",
                    error=feedback_error,
                    response=previous_response,
                    attempts=attempt,
                )
                print(
                    f" [ai:{job_id}] Error after {attempt} attempts: {feedback_error}"
                )
                return

            _update_ai_job(
                job_id,
                status="retrying",
                error=feedback_error,
                response=previous_response,
                attempts=attempt,
            )
            print(f" [ai:{job_id}] Attempt {attempt} failed. Sending feedback.")
            print(f" [ai:{job_id}] Feedback: {feedback_error}")
            continue
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"
            _update_ai_job(job_id, status="error", error=error, attempts=attempt)
            print(f" [ai:{job_id}] Error while applying response: {error}")
            print(traceback.format_exc().rstrip())
            return
        finally:
            if image_path is not None:
                _cleanup_ai_context(image_path)


def _submit_ai_request(
    instruction: str,
    type: str = "claude",
    async_: str = "1",
) -> None:
    """Queue a natural-language request and apply its result in submission order."""
    ai_type = type.strip().lower()
    if ai_type not in SUPPORTED_AI_TYPES:
        supported = ", ".join(sorted(SUPPORTED_AI_TYPES))
        print(f" [ai] Unknown type '{type}'. Use one of: {supported}")
        return
    if not instruction or not instruction.strip():
        print(" [ai] Instruction is empty.")
        return

    use_async = _normalize_bool_arg(async_, default=True)
    job_id = next(AI_JOB_COUNTER)
    event = _register_ai_job(job_id, ai_type, instruction.strip())
    _ensure_ai_worker()
    AI_JOB_QUEUE.put(job_id)
    print(
        f" [ai:{job_id}] Using {ai_type}. Queued in the shared session: {instruction!r}"
    )
    if use_async:
        print(f" [ai:{job_id}] Use `ai_status` to check progress.")
        return
    event.wait()


def claude_cmd(instruction: str, async_: str = "1") -> None:
    """Run the local Claude CLI for a PyMOL request."""
    _submit_ai_request(instruction=instruction, type="claude", async_=async_)


def codex_cmd(instruction: str, async_: str = "1") -> None:
    """Run the local Codex CLI for a PyMOL request."""
    _submit_ai_request(instruction=instruction, type="codex", async_=async_)


def ai_status(job_id: str = "all") -> None:
    """Show status of AI jobs."""
    jobs = _snapshot_ai_jobs()
    if not jobs:
        print(" [ai] No jobs.")
        return

    if job_id.strip().lower() != "all":
        try:
            wanted = int(job_id)
        except ValueError:
            print(" [ai] job_id must be an integer or 'all'.")
            return
        jobs = [job for job in jobs if job.get("id") == wanted]
        if not jobs:
            print(f" [ai] No such job: {wanted}")
            return

    for job in sorted(jobs, key=lambda item: int(item["id"])):
        status = job.get("status", "unknown")
        ai_type = job.get("type", "?")
        instruction = job.get("instruction", "")
        attempts = job.get("attempts", 0)
        max_attempts = job.get("max_attempts", AI_MAX_ATTEMPTS)
        print(
            f" [ai:{job['id']}] {status} "
            f"(attempt {attempts}/{max_attempts}, {ai_type}) {instruction}"
        )
        if status == "error" and job.get("error"):
            print(f" [ai:{job['id']}] error: {job['error']}")


def ai_history(limit: str = "all") -> None:
    """Show completed AI turns retained for the current PyMOL session."""
    history = _snapshot_ai_history()
    if limit.strip().lower() != "all":
        try:
            count_value = int(limit)
        except ValueError:
            print(" [ai] limit must be a positive integer or 'all'.")
            return
        if count_value < 1:
            print(" [ai] limit must be positive.")
            return
        history = history[-count_value:]
    if not history:
        print(" [ai] No conversation history.")
        return
    for entry in history:
        print(
            f" [ai:{entry.get('job_id')}] {entry.get('outcome')} "
            f"({entry.get('backend')}) {entry.get('instruction')}"
        )
        if entry.get("response"):
            print(f" [ai:{entry.get('job_id')}] response: {entry.get('response')}")
        if entry.get("error"):
            print(f" [ai:{entry.get('job_id')}] error: {entry.get('error')}")


def ai_clear() -> None:
    """Clear only the in-memory conversation history for this PyMOL session."""
    with AI_JOBS_LOCK:
        removed = len(AI_HISTORY)
        AI_HISTORY.clear()
    print(f" [ai] Cleared {removed} conversation turn(s).")
