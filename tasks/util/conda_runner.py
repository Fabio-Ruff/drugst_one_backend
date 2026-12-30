"""Shared Conda subprocess runner for isolated nf-core / Bioconda CLI tools.

Centralizes `conda` availability check, `conda run --no-capture-output --name <env> --`
invocation, timeout handling, stderr/stdout error formatting, and output file
existence checks for isolated tools (ROBUST-bias-aware, ROBUST, DOMINO, etc.).
"""

import os
import shutil
import subprocess
from collections.abc import Mapping, Sequence
from pathlib import Path


def resolve_conda_executable() -> str:
    """Locate the `conda` binary on the worker PATH or fail fast."""
    conda = shutil.which("conda")
    if conda is None:
        raise RuntimeError("Conda is not available on the task worker PATH, check Docker configuration.")
    
    return conda


def run_conda_tool(
    env_name: str,
    executable: str,
    args: Sequence[str],
    *,
    cwd: Path,
    timeout_seconds: int = 25 * 60, # default 25 still inside the 30 minute rq task timeout!
    expected_output: Path | None = None,
    conda_executable: str | None = None,
    env: Mapping[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run a CLI tool inside a named Conda environment and validate its outcome."""
    conda = conda_executable or resolve_conda_executable()
    # Explicit "--" separator is required so tool flags like "-n" are not consumed by `conda run`.
    command = [conda, "run", "--no-capture-output", "--name", env_name, "--", executable, *[str(arg) for arg in args]]
    process_env = {**os.environ, **{str(k): str(v) for k, v in env.items()}} if env else None

    try:
        result = subprocess.run(command, cwd=cwd, check=False, capture_output=True, text=True, timeout=timeout_seconds, env=process_env)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"{executable} timed out after {timeout_seconds // 60} minutes.") from exc

    if result.returncode:
        error_output = result.stderr.strip() or result.stdout.strip() or "no error output"
        raise RuntimeError(f"{executable} failed (exit {result.returncode}): {error_output}")
    if expected_output is not None and not expected_output.is_file():
        raise RuntimeError(f"{executable} completed without producing {expected_output.name}.")
    
    return result
