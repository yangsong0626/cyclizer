#!/usr/bin/env python3
"""Backward-compatible top-level entrypoint delegating to scripts/fragment_replace.py."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "scripts"))
import fragment_replace  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(fragment_replace.main())
