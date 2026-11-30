"""`quality["post_retro"]` (reads kept) must not overflow.

v2.1.2 and v2.2.0 summed int32 bin arrays with Python's `sum`, which under
numpy 2 stays np.int32 and wraps above 2**31 - 1 kept reads. Real samples
that large need ~100x WGS, so the bin arrays are pre-filled with large
values instead: every bin starts at 2**28, which takes the total past 4e9.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import legacy_convert_v2_1_2 as legacy  # noqa: E402
from test_convert_equality import (  # noqa: E402
    args_for,
    explicit_reads,
    write_alignments,
)

from wisecondorx import convert_tools  # noqa: E402

START = 2**28


class _PrefilledNumpy:
    """numpy, except that zeros() starts every bin at START."""

    def __getattr__(self, name):
        return getattr(np, name)

    @staticmethod
    def zeros(shape, dtype=float):
        return np.full(shape, START, dtype=dtype)


@pytest.fixture(scope="module")
def bam(tmp_path_factory):
    bam, _, _ = write_alignments(
        tmp_path_factory.mktemp("quality"), explicit_reads()
    )
    return bam


def expected_total(bins):
    return sum(
        int(v.sum(dtype=np.int64)) for v in bins.values() if v is not None
    )


def test_post_retro_is_exact_past_int32(bam, monkeypatch):
    monkeypatch.setattr(convert_tools, "np", _PrefilledNumpy())
    bins, qual = convert_tools.convert_reads(args_for(bam, 5e3))
    assert type(qual["post_retro"]) is int
    assert qual["post_retro"] == expected_total(bins)
    assert qual["post_retro"] > 2**31


def test_v2_1_2_wrapped_on_the_same_input(bam, monkeypatch):
    """Documents the bug: the old code gives a wrong total here."""
    monkeypatch.setattr(legacy, "np", _PrefilledNumpy())
    with pytest.warns(RuntimeWarning, match="overflow"):
        bins, qual = legacy.convert_reads(args_for(bam, 5e3))
    assert qual["post_retro"] != expected_total(bins)


def test_post_retro_is_a_python_int(bam):
    bins, qual = convert_tools.convert_reads(args_for(bam, 5e3))
    assert type(qual["post_retro"]) is int
    assert qual["post_retro"] == expected_total(bins)
