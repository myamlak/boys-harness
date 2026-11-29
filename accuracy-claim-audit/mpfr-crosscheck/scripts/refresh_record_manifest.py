#!/usr/bin/env python3
"""Refresh provenance file digests and MANIFEST.sha256 after a README edit."""
import hashlib
import json
from pathlib import Path

RECORD = Path(r"C:\Users\myaml\dev\papers-harness-repo\accuracy-claim-audit\mpfr-crosscheck")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


prov_path = RECORD / "provenance.json"
prov = json.loads(prov_path.read_text(encoding="utf-8"))
files = {}
for path in sorted(RECORD.rglob("*")):
    if path.is_file() and path.name not in ("provenance.json", "MANIFEST.sha256"):
        files[path.relative_to(RECORD).as_posix()] = {
            "sha256": sha256(path), "bytes": path.stat().st_size}
prov["files"] = files
prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

manifest = []
for path in sorted(RECORD.rglob("*")):
    if path.is_file() and path.name != "MANIFEST.sha256":
        manifest.append(f"{sha256(path)}  {path.relative_to(RECORD).as_posix()}")
(RECORD / "MANIFEST.sha256").write_bytes(("\n".join(manifest) + "\n").encode("utf-8"))
print(f"refreshed {len(files)} provenance entries and {len(manifest)} manifest entries")
