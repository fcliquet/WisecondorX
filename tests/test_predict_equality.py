"""Equality harness: `predict`'s normalisation and z-scoring must give exactly
what v2.3.1 gave.

The v2.3.1 code (tests/legacy_predict_v2_3_1.py) looped over bins and null
ratios in Python; the current code is vectorised. Small synthetic references
cover the edge cases: empty reference sets (all distances above the cutoff,
or all reference bins masked), NaN and infinite sample values, chunk
boundaries, autosomal and gender masks that differ, null references of
different widths (down to one null sample, where the z-score is clamped),
non-finite null ratios, bins with too few reference bins, and segments that
are empty, single-bin, all-zero or whole-chromosome. Every result must be
bit-identical, including the type of each z-score (float, the clamp's int,
or the string "nan").
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))

import legacy_predict_v2_3_1 as legacy  # noqa: E402
from wisecondorx import predict_tools  # noqa: E402
from wisecondorx.main import _null_ratios_per_bin  # noqa: E402
from wisecondorx.overall_tools import get_z_score  # noqa: E402
from wisecondorx.predict_control import normalize  # noqa: E402

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")

N_CHR = 24
REFSIZE = 12


def assert_same(a, b):
    np.testing.assert_array_equal(np.asarray(a), np.asarray(b), strict=True)


def _sub_reference(rng, bins_per_chr, keep_frac, gonosomal_only):
    """Reference arrays for one gender ('A' covers chromosomes 1-22, 'F'/'M'
    all 24 with zero autosomal rows, as newref writes them)."""
    n_chr = len(bins_per_chr)
    mask = rng.random(int(np.sum(bins_per_chr))) < keep_frac
    bounds = np.concatenate(([0], np.cumsum(bins_per_chr)))
    masked_per_chr = np.array(
        [int(mask[bounds[c] : bounds[c + 1]].sum()) for c in range(n_chr)]
    )
    cum = np.cumsum(masked_per_chr)
    n = int(cum[-1])
    indexes = np.zeros((n, REFSIZE), dtype=np.int32)
    distances = np.zeros((n, REFSIZE))
    for c in range(n_chr):
        if gonosomal_only and c < 22:
            continue
        start, end = cum[c] - masked_per_chr[c], cum[c]
        for i in range(start, end):
            indexes[i] = rng.choice(n - masked_per_chr[c], REFSIZE, replace=False)
            d = np.sort(rng.gamma(2.0, 1.0, REFSIZE))
            if i == start or rng.random() < 0.05:  # all beyond the cutoff
                d += 1e6
            distances[i] = d
    n_comp = 3
    comps = np.linalg.qr(rng.normal(size=(n, n_comp)))[0].T
    return {
        "bins_per_chr": np.asarray(bins_per_chr),
        "mask": mask,
        "masked_bins_per_chr": masked_per_chr,
        "masked_bins_per_chr_cum": cum,
        "indexes": indexes,
        "distances": distances,
        "pca_components": comps,
        "pca_mean": np.full(n, 1.0 / n),
    }


def make_reference(seed):
    rng = np.random.default_rng(seed)
    bins = rng.integers(20, 90, N_CHR)
    ref = {}
    for key, value in _sub_reference(rng, bins[:22], 0.9, False).items():
        ref[key] = value
    for gender in ("F", "M"):
        for key, value in _sub_reference(rng, bins, 0.85, True).items():
            ref["{}.{}".format(key, gender)] = value
    sample = {
        str(c + 1): rng.poisson(200, bins[c]).astype(np.int32) for c in range(N_CHR)
    }
    # A few empty bins, so ratios and z-scores hit 0, inf and NaN.
    for c in range(N_CHR):
        sample[str(c + 1)][rng.random(bins[c]) < 0.03] = 0
    return ref, sample


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("gender", ["A", "F", "M"])
@pytest.mark.parametrize("chunk", [7, 50000])
def test_normalize_matches_2_3_1(seed, gender, chunk, monkeypatch):
    monkeypatch.setattr(predict_tools, "_NORMALIZE_CHUNK", chunk)
    ref, sample = make_reference(seed)
    args = argparse.Namespace(maskrepeats=5)
    old = legacy.normalize(args, sample, ref, gender)
    new = normalize(args, sample, ref, gender)
    # results_r, results_z, results_w, ref_sizes, m_lr, m_z (+ the cutoff)
    assert len(new) == len(old) + 1
    for a, b in zip(old, new):
        assert_same(a, b)
    if gender != "A":
        # As predict runs it: the gonosomal pass reuses the autosomal cutoff.
        cutoff = normalize(args, sample, ref, "A")[-1]
        reused = normalize(args, sample, ref, gender, optimal_cutoff=cutoff)
        for a, b in zip(old, reused):
            assert_same(a, b)
    # The edge cases were reached.
    assert (old[3] == 0).any()
    assert np.isnan(old[1]).any()


def test_normalize_once_handles_nan_inf_and_masked_values():
    rng = np.random.default_rng(11)
    masked_per_chr = np.array([40, 35, 30])
    cum = np.cumsum(masked_per_chr)
    n = int(cum[-1])
    indexes = np.stack(
        [
            rng.choice(n - masked_per_chr[np.searchsorted(cum, i, "right")], REFSIZE,
                       replace=False)
            for i in range(n)
        ]
    ).astype(np.int32)
    distances = np.sort(rng.gamma(2.0, 1.0, (n, REFSIZE)), axis=1)
    test = rng.normal(1.0, 0.1, n)
    test[rng.random(n) < 0.05] = np.nan
    test[rng.random(n) < 0.05] = np.inf
    test[rng.random(n) < 0.05] = 0.0
    ref = {
        "masked_bins_per_chr": masked_per_chr,
        "masked_bins_per_chr_cum": cum,
        "indexes": indexes,
        "distances": distances,
    }
    old = legacy.normalize_repeat(test, ref, 3.0, 0, 0, "")
    new = predict_tools.normalize_repeat(
        test, indexes, distances, masked_per_chr, cum, 3.0, 0, 0
    )
    for a, b in zip(old, new):
        assert_same(a, b)


def test_weights_and_cutoff_match_2_3_1():
    ref, _ = make_reference(5)
    for ap in ("", ".F", ".M"):
        with np.errstate(divide="ignore"):
            old = legacy.get_weights(ref, ap)
        assert_same(old, predict_tools.get_weights(ref["distances" + ap], chunk=13))
    for repeats in (1, 3, 5):
        assert_same(
            legacy.get_optimal_cutoff(ref, repeats),
            predict_tools.get_optimal_cutoff(ref["distances"], repeats),
        )


def _z_score_inputs(seed, masks, gon_width):
    rng = np.random.default_rng(seed)
    bins = rng.integers(30, 120, N_CHR)
    n_auto = int(bins[:22].sum())
    mask_auto = rng.random(n_auto) < 0.9
    mask_gender = np.concatenate([mask_auto, rng.random(int(bins[22:].sum())) < 0.8])
    if masks == "flip":  # bins both added and dropped
        flip = rng.random(n_auto) < 0.03
        mask_gender[:n_auto] = np.where(flip, ~mask_auto, mask_auto)
    elif masks == "drop":  # bins only dropped: 2.3.1 remapped, rows kept their width
        mask_gender[:n_auto] &= rng.random(n_auto) > 0.03
    mask_gender_auto = mask_gender[:n_auto]
    n_gender = int(mask_gender.sum())

    null_aut = rng.normal(0, 0.05, (int(mask_auto.sum()), 9))
    null_gen = rng.normal(0, 0.05, (n_gender, gon_width))
    for nr in (null_aut, null_gen):
        nr[rng.random(nr.shape) < 0.02] = np.nan
        nr[rng.random(nr.shape) < 0.01] = np.inf
        nr[rng.random(nr.shape) < 0.01] = -np.inf
    nr_rows_all_nan = rng.random(len(null_aut)) < 0.01
    null_aut[nr_rows_all_nan] = np.nan

    ref_sizes = rng.integers(30, 120, n_gender).astype(float)
    args = argparse.Namespace(minrefbins=50)
    rem_input = {"mask": mask_gender, "bins_per_chr": bins}

    # Ratios and weights as predict builds them: remapped autosomal results
    # (0 where the autosomal mask lacks a bin), then post-processed (0 for
    # too few reference bins, inflated with 0 for masked bins).
    auto_positions = np.flatnonzero(mask_auto)
    genome_to_idx = np.full(n_auto, -1)
    genome_to_idx[auto_positions] = np.arange(len(auto_positions))
    missing = genome_to_idx[np.flatnonzero(mask_gender_auto)] < 0
    r = rng.normal(0, 0.1, n_gender)
    r[rng.random(n_gender) < 0.05] = 0.0
    r[: len(missing)][missing] = 0.0
    w = rng.gamma(5.0, 0.2, n_gender)
    w[r == 0] = 0.0
    r_chr = legacy.get_post_processed_result(args, r.copy(), ref_sizes, rem_input)
    w_chr = legacy.get_post_processed_result(args, w.copy(), ref_sizes, rem_input)
    r_chr = [list(np.asarray(x, dtype=float).tolist()) for x in r_chr]

    segments = []
    for c in range(N_CHR):
        segments.append([c, 0, int(bins[c]) - 1, float(rng.normal(0, 0.1))])
        for _ in range(6):
            s = int(rng.integers(0, bins[c]))
            e = int(rng.integers(s, bins[c] + 1))
            segments.append([c, s, e, float(rng.normal(0, 0.3))])
        segments.append([c, 3, 3, 0.1])  # empty
        segments.append([c, 5, 6, 0.1])  # one bin
    # A segment whose bins all have a zero ratio.
    zero_chr = 4
    r_chr[zero_chr][10:20] = [0.0] * 10
    segments.append([zero_chr, 10, 20, 0.2])

    old_nr = legacy.null_ratios_2_3_1(
        args, mask_auto, mask_gender_auto, null_aut, null_gen, ref_sizes, rem_input
    )
    new_nr, sequential = _null_ratios_per_bin(
        mask_auto, mask_gender, null_aut, null_gen, ref_sizes, args.minrefbins, bins
    )
    old = {"results_nr": old_nr, "results_r": r_chr, "results_w": w_chr}
    new = {"results_nr": new_nr, "results_r": r_chr, "results_w": w_chr,
           "results_nr_sequential": sequential}
    return segments, old, new


@pytest.mark.parametrize("seed", [1, 2, 3, 4])
@pytest.mark.parametrize("masks", ["same", "flip", "drop"])
@pytest.mark.parametrize("gon_width", [1, 5, 9, 12])
def test_z_scores_match_2_3_1(seed, masks, gon_width):
    segments, old, new = _z_score_inputs(seed, masks, gon_width)
    if gon_width == 9 and masks != "flip":
        assert new["results_nr_sequential"]
    z_old = legacy.get_z_score(segments, old)
    z_new = get_z_score(segments, new)
    assert [repr(z) for z in z_new] == [repr(z) for z in z_old]
    assert "'nan'" in [repr(z) for z in z_old]
    if gon_width == 1:  # one null sample: sd 0, so the clamp is reached
        assert any(abs(z) == 1000 for z in z_old if not isinstance(z, str))


def test_null_ratios_accept_object_arrays():
    """An object array of per-bin rows gives the same matrix as the 2D array."""
    rng = np.random.default_rng(7)
    bins = np.array([40] * 22 + [30, 20])
    mask_auto = rng.random(int(bins[:22].sum())) < 0.9
    mask_gender = np.concatenate([mask_auto, rng.random(50) < 0.8])
    null_aut = rng.normal(0, 0.05, (int(mask_auto.sum()), 6))
    null_gen = rng.normal(0, 0.05, (int(mask_gender.sum()), 4))
    ref_sizes = rng.integers(30, 120, int(mask_gender.sum())).astype(float)

    def as_objects(a):
        out = np.empty(len(a), dtype=object)
        out[:] = list(a)
        return out

    dense, _ = _null_ratios_per_bin(
        mask_auto, mask_gender, null_aut, null_gen, ref_sizes, 50, bins
    )
    ragged, _ = _null_ratios_per_bin(
        mask_auto, mask_gender, as_objects(null_aut), as_objects(null_gen),
        ref_sizes, 50, bins,
    )
    for a, b in zip(dense, ragged):
        assert_same(a, b)
