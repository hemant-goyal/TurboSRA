#!/usr/bin/env python3
"""Reproducible benchmark comparing TurboSRA v2.0 against installed peers.

Usage:
    python benchmarks/benchmark.py SRR1274307 --out benchmarks/results.json
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import tempfile
import time
from pathlib import Path


def _time_cmd(cmd: list[str], cwd: Path) -> dict[str, object]:
    started = time.perf_counter()
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)
    elapsed = time.perf_counter() - started
    total_bytes = sum(p.stat().st_size for p in cwd.rglob("*") if p.is_file())
    return {
        "cmd": " ".join(cmd),
        "returncode": proc.returncode,
        "elapsed_seconds": round(elapsed, 2),
        "output_bytes": total_bytes,
        "stderr_tail": proc.stderr[-500:] if proc.returncode != 0 else "",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark SRA download tools.")
    parser.add_argument("accession", help="SRA/ENA run accession (e.g. SRR1274307)")
    parser.add_argument("--out", type=Path, default=Path("benchmarks/results.json"))
    args = parser.parse_args()

    candidates: dict[str, list[str]] = {}
    if shutil.which("turbosra"):
        candidates["turbosra-v2"] = [
            "turbosra",
            "fetch",
            args.accession,
            "-o",
            ".",
            "--no-samplesheet",
        ]
    if shutil.which("prefetch") and shutil.which("fasterq-dump"):
        candidates["sra-tools"] = [
            "bash",
            "-c",
            f"prefetch {args.accession} && fasterq-dump --split-files {args.accession}",
        ]
    if shutil.which("fastq-dl"):
        candidates["fastq-dl"] = ["fastq-dl", "--accession", args.accession]
    if shutil.which("kingfisher"):
        candidates["kingfisher"] = [
            "kingfisher",
            "get",
            "-r",
            args.accession,
            "-m",
            "ena-ftp",
            "aws-http",
            "prefetch",
        ]

    if not candidates:
        raise SystemExit("No benchmarkable download tools found on PATH.")

    results: dict[str, object] = {"accession": args.accession, "tools": {}}
    with tempfile.TemporaryDirectory(prefix="turbosra-bench-") as tmp:
        for name, cmd in candidates.items():
            workdir = Path(tmp) / name
            workdir.mkdir(parents=True, exist_ok=True)
            print(f"[BENCH] Running {name}...")
            results["tools"][name] = _time_cmd(cmd, workdir)  # type: ignore[index]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
