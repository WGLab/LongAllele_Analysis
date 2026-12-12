"""Provenance writer (ROADMAP §3): every stage run emits provenance.json with the
config hash, seeds, tool versions, and the exact commands executed."""

import datetime
import hashlib
import json
import os
import subprocess


def file_fingerprint(path, head_bytes=1_048_576):
    """Traceability fingerprint for an input file (Codex-CR SF11): absolute path,
    size, mtime, and sha256 of the first 1MB (full hashing of genome-scale files
    would be prohibitive; size+mtime+head-hash catches swaps and truncations)."""
    if path is None:
        return None
    st = os.stat(path)
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read(head_bytes))
    return {"path": os.path.abspath(path), "size": st.st_size,
            "mtime": int(st.st_mtime), "sha256_head1MB": h.hexdigest()[:16]}


def tool_version(cmd_and_flag):
    """Capture `tool --version`-style output (first line), or an error marker."""
    try:
        out = subprocess.run(cmd_and_flag, capture_output=True, text=True, timeout=30)
        text = (out.stdout or out.stderr).strip().splitlines()
        return text[0] if text else "(no output)"
    except (OSError, subprocess.TimeoutExpired) as exc:
        return f"(unavailable: {exc})"


def write_provenance(out_dir, stage, config_hash_value, seeds=None, commands=None,
                     tool_versions=None, extra=None):
    payload = {
        "stage": stage,
        "config_hash": config_hash_value,
        "written_at": datetime.datetime.now().astimezone().isoformat(),
        "seeds": seeds or {},
        "commands": commands or [],
        "tool_versions": tool_versions or {},
        "extra": extra or {},
    }
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"provenance_{stage}.json")
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
    return path
