#!/usr/bin/env python3
"""Rewrite DAGMan layer:index node identifiers as layer_0000 in place."""

import re
import sys
from pathlib import Path

TOKEN = re.compile(r"(?<!\S)([A-Za-z][A-Za-z0-9_.-]*):(\d+)(?!\S)")


def main():
    if len(sys.argv) < 2:
        raise SystemExit(f"usage: {sys.argv[0]} DAG [DAG ...]")
    for name in sys.argv[1:]:
        path = Path(name)
        original = path.read_text(encoding="utf-8")
        rewritten = TOKEN.sub(lambda m: f"{m.group(1)}_{int(m.group(2)):04d}", original)
        path.write_text(rewritten, encoding="utf-8")
        print(f"normalized DAG node names: {path}")


if __name__ == "__main__":
    main()
