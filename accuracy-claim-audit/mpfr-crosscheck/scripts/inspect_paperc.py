#!/usr/bin/env python3
"""Inspect Paper C's stored F0/F1 validation samples and edge values."""
import json
from pathlib import Path

BASE = Path(r"C:\Users\myaml\dev\papers-harness-repo\coefficient-count-sweep\results-second-instance-f1")

p = BASE / "f1_validation.json"
d = json.loads(p.read_text())
print("=== f1_validation.json ===")
print("top keys:", list(d))
print(json.dumps(d, indent=1)[:6000])

p2 = BASE / "analysis.json"
d2 = json.loads(p2.read_text())
print("\n=== analysis.json ===")
print("top keys:", list(d2))
for key, value in d2.items():
    if isinstance(value, dict):
        print(f"  {key}: dict keys {list(value)[:12]}")
    elif isinstance(value, list):
        print(f"  {key}: list len {len(value)}; first={value[:2]}")
    else:
        print(f"  {key}: {value!r}")
