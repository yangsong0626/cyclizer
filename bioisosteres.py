#!/usr/bin/env python3
"""Backward-compatible top-level entrypoint delegating to scripts/bioisosteres.py."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "scripts"))
import bioisosteres  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(bioisosteres.main())
