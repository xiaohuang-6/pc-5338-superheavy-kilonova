#!/usr/bin/env python3
"""Build deterministic SHA-256 manifest.json for the repository."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def should_include(rel: Path) -> bool:
    parts = rel.parts
    if parts[0] == ".git":
        return False
    if "__pycache__" in parts or rel.suffix == ".pyc":
        return False
    if rel.as_posix() in ("manifest.json", "check_output.txt"):
        return False
    return True


def main() -> None:
    files = {}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if not should_include(rel):
            continue
        data = p.read_bytes()
        files[rel.as_posix()] = {
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
        }
    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-005338",
        "file_count": len(files),
        "files": files,
    }
    (ROOT / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    print(f"MANIFEST_BUILT file_count={len(files)}")


if __name__ == "__main__":
    main()
