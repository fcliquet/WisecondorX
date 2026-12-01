"""Equality harness: `predict --resegment` / `--resegment-all` must give
exactly what v2.4.0 gave when a seed is set.

v2.4.0 (tests/legacy_resegment_v2_4_0.py) ran include/CBS.R once per
segment; the current code runs CBS on every segment in one Rscript run, and
CBS.R resets the seed before each one. Synthetic segment tables cover
aberrant and neutral segments, segments too short or too empty to resegment,
embedded gains and losses, zero (blacklisted) bins and NaN gaps long enough
to split a sub-segment, both z-score and beta mode, and a separate
--resegment-alpha. The main CBS pass goes through the same CBS.R, so its
output is compared with the frozen 2.4.0 CBS.R too.

Needs Rscript with DNAcopy and jsonlite; skipped otherwise.
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))

import legacy_resegment_v2_4_0 as legacy  # noqa: E402
from wisecondorx import predict_tools  # noqa: E402
from wisecondorx.overall_tools import exec_R  # noqa: E402


def _have_r_packages():
    if shutil.which("Rscript") is None:
        return False
    cmd = ["Rscript", "-e", "library(DNAcopy); library(jsonlite)"]
    return subprocess.run(cmd, capture_output=True).returncode == 0


pytestmark = pytest.mark.skipif(
    not _have_r_packages(), reason="needs Rscript with DNAcopy and jsonlite"
)

WD = str(Path(predict_tools.__file__).parent)
BINSIZE = 5000
GAP_SIZE = 50000  # 10 bins: NaN runs longer than that split a segment


def _args(tmp_path, seed, beta=None, resegment_alpha=None):
    return argparse.Namespace(
        outid=str(tmp_path / "sample"),
        seed=seed,
        alpha=1e-4,
        resegment_alpha=resegment_alpha,
        beta=beta,
        zscore=5,
        gap_size=GAP_SIZE,
    )


def _rem_input(args, ref_gender="M"):
    return {"args": args, "wd": WD, "binsize": BINSIZE, "ref_gender": ref_gender}


def make_results(seed, n_chr=24):
    """results_r / _w / _z per chromosome and a results_c segment table
    ([chr, start, end, z, ratio]) as exec_cbs leaves them."""
    rng = np.random.default_rng(seed)
    results = {"results_r": [], "results_w": [], "results_z": [], "results_c": []}
    for chrom in range(n_chr):
        n = int(rng.integers(150, 400))
        r = rng.normal(0, 0.08, n)
        # embedded gains and losses
        for _ in range(int(rng.integers(0, 4))):
            s = int(rng.integers(0, n - 20))
            length = int(rng.integers(5, 60))
            r[s : s + length] += rng.choice([-1, 1]) * rng.uniform(0.25, 0.8)
        # blacklisted bins, scattered and in runs (some longer than GAP_SIZE)
        r[rng.random(n) < 0.03] = 0
        for _ in range(int(rng.integers(0, 3))):
            s = int(rng.integers(0, n - 30))
            r[s : s + int(rng.integers(2, 25))] = 0
        w = rng.uniform(0.2, 1.5, n)
        z = np.where(r != 0, r / 0.08 + rng.normal(0, 1, n), 0)
        results["results_r"].append(r.tolist())
        results["results_w"].append(w.tolist())
        results["results_z"].append(z.tolist())

        # segment table: a few segments per chromosome, some tiny
        cuts = np.sort(rng.choice(np.arange(1, n), int(rng.integers(1, 5)), replace=False))
        bounds = [0, *cuts.tolist(), n]
        for s, e in zip(bounds[:-1], bounds[1:]):
            e -= 1
            seg_r = r[s : e + 1]
            ratio = float(np.mean(seg_r[seg_r != 0])) if np.any(seg_r != 0) else 0.0
            if rng.random() < 0.3:
                seg_z = float(rng.choice([-1, 1]) * rng.uniform(5.5, 20))
            else:
                seg_z = float(rng.uniform(-4, 4))
            results["results_c"].append([chrom, s, e, seg_z, ratio])
        # a segment too short to resegment, and one that is almost all zero
        results["results_c"].append([chrom, n - 4, n - 1, 9.0, 0.5])
    results["results_r"][0][10:40] = [0.0] * 27 + [0.3, 0.0, 0.0]
    results["results_c"].append([0, 10, 39, 12.0, 0.3])
    return results


def _segments(results):
    """(residuals, weights) for every segment the resegment pass would run."""
    out = []
    for seg in results["results_c"]:
        x = predict_tools._resegment_input(results, seg, 3)
        if x is not None:
            out.append(x)
    return out


@pytest.mark.parametrize("seed", [1, 42])
def test_cbs_batch_matches_one_run_per_segment(tmp_path, seed):
    results = make_results(seed)
    segments = _segments(results)[:40]
    rem_input = _rem_input(_args(tmp_path, seed=seed))
    expected = [
        legacy._run_cbs_on_segment(rem_input, res, w) for res, w in segments
    ]
    assert any(len(x) > 1 for x in expected)  # CBS split something
    got = predict_tools._run_cbs_on_segments(rem_input, segments)
    assert got == expected
    assert not list(tmp_path.iterdir())  # temporary JSON files removed


def test_cbs_batch_empty(tmp_path):
    rem_input = _rem_input(_args(tmp_path, seed=1))
    assert predict_tools._run_cbs_on_segments(rem_input, []) == []


@pytest.mark.parametrize(
    "seed, beta, resegment_alpha",
    [(1, None, None), (7, None, 0.01), (3, 0.2, None), (11, 0.2, 0.01)],
)
def test_resegment_all_segments(tmp_path, seed, beta, resegment_alpha):
    results = make_results(seed, n_chr=8)
    rem_input = _rem_input(_args(tmp_path, seed, beta, resegment_alpha))
    expected = legacy.resegment_all_segments(rem_input, results)
    assert expected
    assert predict_tools.resegment_all_segments(rem_input, results) == expected


@pytest.mark.parametrize(
    "seed, beta, resegment_alpha",
    [(1, None, None), (5, None, 0.01), (3, 0.2, None)],
)
def test_resegment_aberrations(tmp_path, seed, beta, resegment_alpha):
    results = make_results(seed, n_chr=12)
    rem_input = _rem_input(_args(tmp_path, seed, beta, resegment_alpha))
    expected = legacy.resegment_aberrations(rem_input, results)
    assert predict_tools.resegment_aberrations(rem_input, results) == expected


def test_unseeded_is_valid(tmp_path):
    """Without --seed exact identity is impossible (each 2.4.0 run had its
    own random state); the batched run must still give valid sub-segments."""
    results = make_results(2, n_chr=6)
    rem_input = _rem_input(_args(tmp_path, seed=None))
    segments = _segments(results)
    got = predict_tools._run_cbs_on_segments(rem_input, segments)
    assert len(got) == len(segments)
    for (res, _), subs in zip(segments, got):
        assert subs
        for s, e, r in subs:
            # e is CBS.R's 1-based end, used as an inclusive 0-based one
            assert 0 <= s < e <= len(res)
            assert np.isfinite(r)
    nested = predict_tools.resegment_all_segments(rem_input, results)
    assert all(x[-1] == "nested" for x in nested)


@pytest.mark.parametrize("ref_gender", ["M", "F"])
def test_main_cbs_pass_matches_2_4_0(tmp_path, ref_gender):
    """exec_cbs's single-input mode of CBS.R is unchanged."""
    results = make_results(9)
    n_chr = 24 if ref_gender == "M" else 23
    json_dict = {
        "ref_gender": ref_gender,
        "alpha": "1e-04",
        "binsize": str(BINSIZE),
        "seed": "1",
        "gap_size": str(GAP_SIZE),
        "results_r": results["results_r"][:n_chr],
        "results_w": results["results_w"][:n_chr],
        "infile": str(tmp_path / "cbs_01.json"),
        "outfile": str(tmp_path / "cbs_02.json"),
    }
    expected = exec_R({**json_dict, "R_script": legacy.CBS_R})
    got = exec_R({**json_dict, "R_script": os.path.join(WD, "include", "CBS.R")})
    assert len(expected) > n_chr
    assert got == expected
