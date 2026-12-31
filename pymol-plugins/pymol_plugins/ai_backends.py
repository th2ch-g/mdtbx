"""Run the local Claude and Codex command-line tools."""

from __future__ import annotations

import base64
import json
import subprocess
import tempfile
from pathlib import Path

AI_TIMEOUT_SEC = 180


AI_MAX_RESPONSE_CHARS = 128 * 1024


def _run_subprocess(
    args: list[str],
    stdin: str | None = None,
    cwd: str | Path | None = None,
) -> subprocess.CompletedProcess:
    return subprocess.run(
        args,
        input=stdin or "",
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=AI_TIMEOUT_SEC,
        check=False,
    )


def _collect_text_from_message_content(content: object) -> str:
    if isinstance(content, str):
        return content

    if not isinstance(content, list):
        return ""

    texts: list[str] = []
    for block in content:
        if not isinstance(block, dict):
            continue
        if block.get("type") == "text" and isinstance(block.get("text"), str):
            texts.append(block["text"])
    return "".join(texts)


def _parse_claude_stream_json(stdout: str) -> str:
    """Return the answer from Claude stream-json output.

    The result event repeats the text of the assistant events, so only one of
    the sources may be used; otherwise every command would run twice.
    """
    results: list[str] = []
    messages: list[str] = []
    deltas: list[str] = []
    plain: list[str] = []

    for line in filter(None, map(str.strip, stdout.splitlines())):
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            plain.append(line)
            continue
        if not isinstance(event, dict):
            continue
        event_type = event.get("type")
        if event_type == "result" and isinstance(event.get("result"), str):
            results.append(event["result"])
        elif event_type == "assistant" and isinstance(event.get("message"), dict):
            messages.append(
                _collect_text_from_message_content(event["message"].get("content"))
            )
        elif event_type == "stream_event" and isinstance(event.get("event"), dict):
            delta = event["event"].get("delta")
            if isinstance(delta, dict) and delta.get("type") == "text_delta":
                deltas.append(str(delta.get("text", "")))

    for texts, separator in (
        (results[-1:], ""),
        (messages, "\n"),
        (deltas, ""),
        (plain, "\n"),
    ):
        answer = separator.join(text for text in texts if text.strip()).strip()
        if answer:
            return answer
    return ""


def _run_claude(prompt: str, image_path: Path) -> str:
    """Run Claude Code in stream-json mode to attach an image."""
    image_b64 = base64.b64encode(image_path.read_bytes()).decode("ascii")
    payload = {
        "type": "user",
        "message": {
            "role": "user",
            "content": [
                {"type": "text", "text": prompt},
                {
                    "type": "image",
                    "source": {
                        "type": "base64",
                        "media_type": "image/png",
                        "data": image_b64,
                    },
                },
            ],
        },
    }

    result = _run_subprocess(
        [
            "claude",
            "--print",
            "--verbose",
            "--safe-mode",
            "--tools",
            "",
            "--permission-mode",
            "dontAsk",
            "--input-format",
            "stream-json",
            "--no-session-persistence",
            "--output-format",
            "stream-json",
        ],
        stdin=json.dumps(payload) + "\n",
    )
    if result.returncode != 0:
        stderr = result.stderr.strip() or result.stdout.strip()
        raise RuntimeError(
            f"claude command failed (exit {result.returncode}):\n{stderr}"
        )
    return _parse_claude_stream_json(result.stdout)


def _run_codex(prompt: str, image_path: Path) -> str:
    """Run Codex in an ephemeral read-only sandbox with an attached screenshot."""
    with tempfile.TemporaryDirectory(prefix="pymol-codex-") as tmpdir:
        output_path = Path(tmpdir) / "codex-last-message.txt"
        result = _run_subprocess(
            [
                "codex",
                "--ask-for-approval",
                "never",
                "exec",
                "--ephemeral",
                "--sandbox",
                "read-only",
                "--skip-git-repo-check",
                "-c",
                "model_reasoning_effort=high",
                "--image",
                str(image_path),
                "--output-last-message",
                str(output_path),
                prompt,
            ],
            cwd=tmpdir,
        )
        if result.returncode != 0:
            stderr = result.stderr.strip() or result.stdout.strip()
            raise RuntimeError(
                f"codex command failed (exit {result.returncode}):\n{stderr}"
            )
        if output_path.is_symlink():
            raise RuntimeError("codex output path unexpectedly became a symlink")
        if output_path.is_file():
            if output_path.stat().st_size > AI_MAX_RESPONSE_CHARS:
                raise RuntimeError("codex response exceeded the size limit")
            return output_path.read_text().strip()
        stdout = result.stdout.strip()
        if len(stdout) > AI_MAX_RESPONSE_CHARS:
            raise RuntimeError("codex response exceeded the size limit")
        return stdout


def _request_ai_response(ai_type: str, prompt: str, image_path: Path) -> str:
    if ai_type == "claude":
        return _run_claude(prompt, image_path)
    return _run_codex(prompt, image_path)
