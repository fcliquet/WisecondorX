"""The C counter (csrc/wcx_count.c) must give exactly what v2.1.2 gave.

Same synthetic BAM/CRAM files and oracle as test_convert_equality.py, read
through `convert --counter c`, with 1 and 4 decompression threads.

wcx-count is compiled for the tests against htslib found under $HTSLIB_PREFIX,
$CONDA_PREFIX, /opt/homebrew, /usr/local or /usr (the tests are skipped if
there is none), or taken from $WCX_COUNT (a prebuilt binary, as in the Docker
image).
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import legacy_convert_v2_1_2 as legacy  # noqa: E402
from test_convert_equality import (  # noqa: E402
    BINSIZES,
    args_for,
    assert_same,
)

from wisecondorx import convert_tools  # noqa: E402
from wisecondorx.main import tool_convert  # noqa: E402

SOURCE = Path(__file__).parent.parent / "csrc" / "wcx_count.c"


def htslib_prefix():
    candidates = [
        os.environ.get("HTSLIB_PREFIX"),
        os.environ.get("CONDA_PREFIX"),
        "/opt/homebrew",
        "/usr/local",
        "/usr",
    ]
    for p in candidates:
        if p and (Path(p) / "include" / "htslib" / "sam.h").exists():
            return p
    return None


@pytest.fixture(scope="session")
def wcx_count(tmp_path_factory):
    """Directory holding a `wcx-count` executable."""
    bindir = tmp_path_factory.mktemp("bin")
    exe = bindir / "wcx-count"
    prebuilt = os.environ.get("WCX_COUNT")
    if prebuilt:
        exe.symlink_to(Path(prebuilt).resolve())
        return bindir
    prefix = htslib_prefix()
    cc = os.environ.get("CC", "cc")
    if prefix is None or shutil.which(cc) is None:
        pytest.skip("no htslib or C compiler to build wcx-count")
    lib = os.path.join(prefix, "lib")
    subprocess.run(
        [cc, "-O2", "-Wall", "-Wextra", "-Werror"]
        + ["-I" + os.path.join(prefix, "include"), "-o", str(exe)]
        + [str(SOURCE), "-L" + lib, "-Wl,-rpath," + lib, "-lhts"],
        check=True,
    )
    return bindir


@pytest.fixture
def on_path(wcx_count, monkeypatch):
    monkeypatch.setenv(
        "PATH", str(wcx_count) + os.pathsep + os.environ["PATH"]
    )
    return wcx_count / "wcx-count"


@pytest.fixture
def c_only(on_path, monkeypatch):
    """Make sure the pysam loop is not what produced the counts."""

    def refuse(*a, **k):
        raise AssertionError("the pysam loop was used")

    monkeypatch.setattr(convert_tools, "count_with_pysam", refuse)
    return on_path


@pytest.mark.parametrize("cpus", [1, 4])
@pytest.mark.parametrize("binsize", BINSIZES)
@pytest.mark.parametrize("normdup", [False, True])
def test_cram_matches_v2_1_2(alignments, c_only, binsize, normdup, cpus):
    _, cram, fasta = alignments
    old = legacy.convert_reads(
        args_for(cram, binsize, reference=fasta, normdup=normdup)
    )
    new = convert_tools.convert_reads(
        args_for(cram, binsize, normdup=normdup, counter="c", cpus=cpus)
    )
    assert_same(new, old)
    assert new[1]["post_retro"] > 0


@pytest.mark.parametrize("cpus", [1, 4])
@pytest.mark.parametrize("binsize", BINSIZES)
@pytest.mark.parametrize("normdup", [False, True])
def test_bam_matches_v2_1_2(alignments, c_only, binsize, normdup, cpus):
    bam, _, _ = alignments
    old = legacy.convert_reads(args_for(bam, binsize, normdup=normdup))
    new = convert_tools.convert_reads(
        args_for(bam, binsize, normdup=normdup, counter="c", cpus=cpus)
    )
    assert_same(new, old)


def test_cram_with_reference_matches_v2_1_2(alignments, c_only):
    _, cram, fasta = alignments
    old = legacy.convert_reads(args_for(cram, 5e3, reference=fasta))
    new = convert_tools.convert_reads(
        args_for(cram, 5e3, reference=fasta, counter="c")
    )
    assert_same(new, old)


def test_npz_file_identical_to_pysam_loop(alignments, on_path, tmp_path):
    _, cram, _ = alignments
    out_c, out_py = tmp_path / "c.npz", tmp_path / "py.npz"
    tool_convert(args_for(cram, 1e3, outfile=out_c, counter="c", cpus=2))
    tool_convert(args_for(cram, 1e3, outfile=out_py, counter="python"))
    c, py = (np.load(f, allow_pickle=True) for f in (out_c, out_py))
    assert sorted(c.files) == sorted(py.files)
    assert c["binsize"].dtype == py["binsize"].dtype
    assert c["binsize"] == py["binsize"]
    assert_same(
        (c["sample"].item(), c["quality"].item()),
        (py["sample"].item(), py["quality"].item()),
    )
    assert type(c["quality"].item()["post_retro"]) is int


def test_auto_uses_wcx_count_when_on_path(on_path):
    assert convert_tools.find_counter("auto") == str(on_path)
    assert convert_tools.find_counter("python") is None


def test_auto_falls_back_to_pysam(monkeypatch, tmp_path):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert convert_tools.find_counter("auto") is None
    with pytest.raises(SystemExit):
        convert_tools.find_counter("c")


def test_failure_is_not_hidden(alignments, on_path, tmp_path):
    """A wcx-count error stops convert; no silent fallback to pysam."""
    _, cram, _ = alignments
    no_index = tmp_path / "no_index.cram"
    shutil.copy(cram, no_index)
    with pytest.raises(SystemExit):
        convert_tools.convert_reads(args_for(no_index, 5e3, counter="c"))


@pytest.mark.parametrize("binsize", ["0", "-5", "abc", "5000x"])
def test_rejects_bad_bin_size(alignments, on_path, tmp_path, binsize):
    _, cram, _ = alignments
    res = subprocess.run(
        [str(on_path), "--", str(cram), binsize, str(tmp_path / "o"), "chr1"],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 1
    assert "invalid bin size" in res.stderr
