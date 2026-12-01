"""Frozen copy of WisecondorX 2.4.0's predict resegmentation (one Rscript
run per segment).

The oracle for tests/test_resegment_equality.py: the batched code in
src/wisecondorx (every segment in one Rscript run) must give exactly the
same nested segments when a seed is set. Copied verbatim from v2.4.0
(`a42d06a`): predict_tools._run_cbs_on_segment, resegment_aberrations and
resegment_all_segments, except that _run_cbs_on_segment runs the frozen
copy of 2.4.0's include/CBS.R (tests/legacy_CBS_v2_4_0.R).
Do not edit.
"""

import os
from pathlib import Path

import numpy as np

# Unchanged since 2.4.0, so taken from the package.
from wisecondorx.overall_tools import exec_R
from wisecondorx.predict_tools import (
    _get_aberrant_segments,
    _passes_aberration_filter,
    _scan_for_focal_events,
)

CBS_R = str(Path(__file__).parent / "legacy_CBS_v2_4_0.R")


def _run_cbs_on_segment(rem_input, residuals, weights, alpha_override=None):
    json_cbs_dir = os.path.abspath(rem_input["args"].outid + "_reseg_tmp")
    # CBS.R expects results_r to have 23 (female) or 24 (male) chromosome lists.
    # We put our segment data in "chr 1" and pad the rest with single-zero lists.
    # Using [0] instead of [] avoids R's 1:0 == c(1,0) bug; the zeros become NA
    # in CBS.R (line 41) and all-NA chromosomes are skipped (lines 56-62).
    n_chrs = 23  # use "F" gender for simplicity
    padded_r = [list(residuals)] + [[0] for _ in range(n_chrs - 1)]
    padded_w = [[float(w) for w in weights]] + [[0] for _ in range(n_chrs - 1)]
    gap_size = getattr(rem_input["args"], "gap_size", 2000000)
    alpha = alpha_override if alpha_override is not None else rem_input["args"].alpha
    json_dict = {
        "R_script": CBS_R,
        "ref_gender": "F",
        "alpha": str(alpha),
        "binsize": str(rem_input["binsize"]),
        "seed": str(rem_input["args"].seed),
        "gap_size": str(gap_size),
        "results_r": padded_r,
        "results_w": padded_w,
        "infile": str("{}_01.json".format(json_cbs_dir)),
        "outfile": str("{}_02.json".format(json_cbs_dir)),
    }
    cbs_out = exec_R(json_dict)
    sub_segs = []
    if cbs_out:
        for seg in cbs_out:
            # Only take segments from chr 1 (our actual data)
            if int(seg["chr"]) == 1:
                sub_segs.append((int(seg["s"]), int(seg["e"]), seg["r"]))
    return sub_segs


def resegment_aberrations(rem_input, results, min_bins=3):
    aberrant_segments = _get_aberrant_segments(rem_input, results)
    nested = []
    reseg_alpha = getattr(rem_input["args"], "resegment_alpha", None)

    for seg in aberrant_segments:
        chrom, start, end, seg_z, seg_ratio = seg
        seg_len = end - start + 1

        if seg_len < min_bins * 2:
            continue

        bin_ratios = results["results_r"][chrom][start : end + 1]
        bin_weights = results["results_w"][chrom][start : end + 1]

        valid_count = sum(1 for r in bin_ratios if r != 0)
        if valid_count < min_bins * 2:
            continue

        residuals = [r - seg_ratio if r != 0 else 0 for r in bin_ratios]

        sub_segments = _run_cbs_on_segment(rem_input, residuals, bin_weights, alpha_override=reseg_alpha)

        for sub_s, sub_e, sub_ratio in sub_segments:
            sub_len = sub_e - sub_s + 1
            if sub_len < min_bins:
                continue
            if sub_len > seg_len * 0.9:
                continue

            abs_ratio = seg_ratio + sub_ratio

            if rem_input["args"].beta is not None:
                if abs(sub_ratio) < rem_input["args"].beta / 4:
                    continue
            else:
                if abs(sub_ratio) < 0.1:
                    continue

            abs_start = start + sub_s
            abs_end = start + sub_e

            bin_z = results["results_z"][chrom][abs_start : abs_end + 1]
            valid_z = [z for z in bin_z if z != 0]
            if valid_z:
                sub_z = float(np.mean(valid_z))
            else:
                sub_z = "nan"

            nested.append([chrom, abs_start, abs_end, sub_z, abs_ratio, "nested"])

    return nested


def resegment_all_segments(rem_input, results, min_bins=3):
    """Re-run CBS on ALL segments to detect embedded events.

    Unlike resegment_aberrations() which only processes aberrant segments,
    this function processes every segment using a two-pass approach:

    1. CBS pass: Re-runs CBS on segment residuals (same as resegment_aberrations)
       to find moderate-size embedded events.
    2. Scan pass: For large neutral segments where CBS has limited power, uses a
       z-score-based scanning approach to detect small focal CNVs (e.g. the
       KANSL1 duplication hidden in an 8 Mb neutral segment).

    Sub-segments from neutral parents are filtered using the same aberration
    thresholds (z-score or beta) as primary segments.
    """
    all_segments = results["results_c"]
    nested = []
    reseg_alpha = getattr(rem_input["args"], "resegment_alpha", None)

    # Determine which segments are aberrant for adaptive filtering
    aberrant_set = set()
    for seg in _get_aberrant_segments(rem_input, results):
        aberrant_set.add((seg[0], seg[1], seg[2]))

    for seg in all_segments:
        chrom, start, end, seg_z, seg_ratio = seg[:5]
        seg_len = end - start + 1
        is_aberrant = (chrom, start, end) in aberrant_set

        if seg_len < min_bins * 2:
            continue

        bin_ratios = results["results_r"][chrom][start : end + 1]
        bin_weights = results["results_w"][chrom][start : end + 1]

        valid_count = sum(1 for r in bin_ratios if r != 0)
        if valid_count < min_bins * 2:
            continue

        residuals = [r - seg_ratio if r != 0 else 0 for r in bin_ratios]

        # Pass 1: CBS on residuals (good for moderate-size events)
        sub_segments = _run_cbs_on_segment(rem_input, residuals, bin_weights, alpha_override=reseg_alpha)

        for sub_s, sub_e, sub_ratio in sub_segments:
            sub_len = sub_e - sub_s + 1
            if sub_len < min_bins:
                continue
            if sub_len > seg_len * 0.9:
                continue

            abs_ratio = seg_ratio + sub_ratio

            if is_aberrant:
                if rem_input["args"].beta is not None:
                    if abs(sub_ratio) < rem_input["args"].beta / 4:
                        continue
                else:
                    if abs(sub_ratio) < 0.1:
                        continue
            else:
                if not _passes_aberration_filter(rem_input, chrom, abs_ratio):
                    continue

            abs_start = start + sub_s
            abs_end = start + sub_e

            bin_z = results["results_z"][chrom][abs_start : abs_end + 1]
            valid_z = [z for z in bin_z if z != 0]
            if valid_z:
                sub_z = float(np.mean(valid_z))
            else:
                sub_z = "nan"

            if not is_aberrant and rem_input["args"].beta is None:
                if isinstance(sub_z, str) or abs(sub_z) < rem_input["args"].zscore:
                    continue

            nested.append([chrom, abs_start, abs_end, sub_z, abs_ratio, "nested"])

        # Pass 2: Z-score scanning for small focal events in large neutral segments
        # CBS struggles to detect <50 aberrant bins in >1000-bin segments;
        # scanning for runs of extreme z-scores catches these.
        if not is_aberrant and seg_len >= min_bins * 10:
            scan_results = _scan_for_focal_events(
                results, chrom, start, end, seg_ratio, min_bins, rem_input
            )
            nested.extend(scan_results)

    return nested
