"""Cross-platform helpers for optional R golden tests."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path


def find_rscript() -> str:
    for key in ("RSCRIPT", "R"):
        val = os.environ.get(key)
        if not val:
            continue
        candidate = Path(val)
        if candidate.is_file():
            return str(candidate.resolve())
        if candidate.name.lower() in {"r.exe", "r"}:
            sibling = candidate.with_name(
                "Rscript.exe" if os.name == "nt" else "Rscript"
            )
            if sibling.is_file():
                return str(sibling.resolve())
        found = shutil.which(val)
        if found:
            return found
    return shutil.which("Rscript") or ""


def r_path(path: os.PathLike[str] | str) -> str:
    """Absolute POSIX path safe inside single-quoted R string literals."""
    return Path(path).resolve().as_posix().replace("'", r"'\''")


def work_tmp() -> Path:
    root = Path(os.environ.get("ALGORITHM_OPT_TMP", tempfile.gettempdir()))
    path = root / "algorithm_opt_pipeline"
    path.mkdir(parents=True, exist_ok=True)
    return path


RSCRIPT = find_rscript()
TMP = work_tmp()


def rscript_available() -> bool:
    return bool(RSCRIPT) and Path(RSCRIPT).is_file()


def r_library_available(*packages: str) -> bool:
    """True only if Rscript can load every named package (skip if missing/crash)."""
    if not rscript_available() or not packages:
        return False
    quoted = ", ".join(f"'{p}'" for p in packages)
    code = (
        f"for (p in c({quoted})) "
        "suppressPackageStartupMessages(library(p, character.only=TRUE))"
    )
    try:
        subprocess.run(
            [RSCRIPT, "--vanilla", "-e", code],
            check=True,
            capture_output=True,
            timeout=60,
        )
        return True
    except (subprocess.CalledProcessError, OSError, subprocess.TimeoutExpired):
        return False
