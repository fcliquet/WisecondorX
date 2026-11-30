"""Fixtures shared by the convert tests (defined in test_convert_equality)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_convert_equality import (  # noqa: E402,F401
    alignments,
    no_reference_lookup,
)
