#!/usr/bin/env python3
"""Rerun finite audit checks and compare their JSON with the archived outputs.

These calculations do not constitute formal verification of the proof.
Requires Python 3.10+ and the standard library. Do not run with -O.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CASES = (
    ("verify_scalar_system.py", "scalar_system_results.json"),
    ("verify_margin.py", "margin_results.json"),
    ("native_contact_check.py", "native_contact_results.json"),
    ("native_matrix_check.py", "native_matrix_results.json"),
)

def main() -> int:
    if not __debug__:
        print("ERROR: run without -O; assertions are part of these checks.", file=sys.stderr)
        return 2
    summary = []
    for script, result_file in CASES:
        path = HERE / result_file
        baseline = json.loads(path.read_text()) if path.exists() else None
        print(f"Running {script} ...", flush=True)
        p = subprocess.run([sys.executable, str(HERE / script)], cwd=HERE,
                           text=True, capture_output=True, check=False)
        if p.returncode:
            print(p.stdout)
            print(p.stderr, file=sys.stderr)
            return p.returncode
        if not path.exists():
            print(f"ERROR: missing output {result_file}", file=sys.stderr)
            return 1
        generated = json.loads(path.read_text())
        if baseline is not None and generated != baseline:
            print(f"ERROR: changed result {result_file}", file=sys.stderr)
            return 1
        summary.append({"script": script, "result": result_file,
                        "matched_archive": baseline is not None,
                        "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
        print(f"PASS: {script}; results match archive.", flush=True)
    result = {"passed": True, "scope": "Finite checks; not formal proof verification.",
              "checks": summary}
    (HERE / "verification_summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print("All finite checks passed. External inputs and the proofs remain separate.")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
