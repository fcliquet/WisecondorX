# WisecondorX

import json
import logging
import os
import subprocess
import sys
import math

import numpy as np

"""
Scales the bin size of a sample.npz to the one  
requested for the reference
"""


def scale_sample(sample, from_size, to_size):
    if not to_size or from_size == to_size:
        return sample

    if to_size == 0 or from_size == 0 or to_size < from_size or to_size % from_size > 0:
        logging.critical(
            "Impossible binsize scaling requested: {} to {}".format(
                int(from_size), int(to_size)
            )
        )
        sys.exit()

    return_sample = dict()
    scale = to_size / from_size
    for chr_name in sample:
        chr_data = sample[chr_name]
        new_len = int(np.ceil(len(chr_data) / float(scale)))
        scaled_chr = np.zeros(new_len, dtype=np.int32)
        for i in range(new_len):
            scaled_chr[i] = np.sum(chr_data[int(i * scale) : int(i * scale + scale)])
            return_sample[chr_name] = scaled_chr
    return return_sample


"""
Levels gonosomal reads with the one at the autosomes.
"""


def gender_correct(sample, gender):
    if gender == "M":
        sample["23"] = sample["23"] * 2
        sample["24"] = sample["24"] * 2

    return sample


"""
Communicates with R. Outputs new json dictionary,
resulting from R, if 'outfile' is a key in the
input json. 'infile' and 'R_script' are mandatory keys
and correspond to the input file required to execute the
R_script, respectively.
"""


def exec_R(json_dict):
    json.dump(json_dict, open(json_dict["infile"], "w"))

    r_cmd = ["Rscript", json_dict["R_script"], "--infile", json_dict["infile"]]
    logging.debug("CBS cmd: {}".format(r_cmd))

    try:
        subprocess.check_call(r_cmd)
    except subprocess.CalledProcessError as e:
        logging.critical("Rscript failed: {}".format(e))
        sys.exit()
    os.remove(json_dict["infile"])
    if "outfile" in json_dict.keys():
        json_out = json.load(open(json_dict["outfile"]))
        os.remove(json_dict["outfile"])
        return json_out


"""
Calculates between sample z-score.
"""


def get_z_score(results_c, results):
    """`results_nr[chr]` is a (bins x null samples) float matrix, NaN where
    there is no information. For each segment, each null sample's ratio is the
    weighted mean of its finite values over the segment's bins with a non-zero
    ratio; the z-score compares the segment ratio with those null ratios.

    Same arithmetic as the per-value loop and np.ma.average of <= 2.3.1, so
    the z-scores are bit-identical: each null sample's sums run over one
    contiguous row, pairwise as a 1D float sum does, or sequentially when
    `results["results_nr_sequential"]` says 2.3.1 summed Python objects (see
    main._null_ratios_per_bin)."""
    results_nr, results_r, results_w = (
        results["results_nr"],
        results["results_r"],
        results["results_w"],
    )
    sequential = results.get("results_nr_sequential", False)
    zs = []
    for segment in results_c:
        c, s, e = segment[0], segment[1], segment[2]
        keep = np.asarray(results_r[c][s:e], dtype=float) != 0
        if not keep.any():
            zs.append("nan")
            continue
        segment_nr = results_nr[c][s:e][keep]
        segment_w = np.asarray(results_w[c][s:e], dtype=float)[keep][:, None]
        finite = np.isfinite(segment_nr)
        # Transposed contiguous copies: one row per null sample.
        weighted = np.ascontiguousarray(np.where(finite, segment_nr * segment_w, 0).T)
        weights = np.ascontiguousarray(np.where(finite, segment_w, 0).T)
        if sequential:
            num = np.cumsum(weighted, axis=1)[:, -1]
            den = np.cumsum(weights, axis=1)[:, -1]
        else:
            num = weighted.sum(axis=1)
            den = weights.sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            null_segments = num / den
        null_segments = null_segments[np.isfinite(null_segments)]
        if len(null_segments) == 0:
            zs.append("nan")
            continue
        null_mean = np.mean(null_segments)
        null_sd = np.std(null_segments)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = (segment[3] - null_mean) / null_sd
        z = min(z, 1000)
        z = max(z, -1000)
        if math.isnan(null_mean) or math.isnan(null_sd):
            z = "nan"
        zs.append(z)
    return zs


"""
Returns MSV, measure for sample-wise noise.
"""


def get_median_segment_variance(results_c, results_r):
    vars = []
    for segment in results_c:
        segment_r = results_r[segment[0]][int(segment[1]) : int(segment[2])]
        segment_r = [x for x in segment_r if x != 0]
        if segment_r:
            var = np.var(segment_r)
            vars.append(var)
    return np.median(vars)


"""
Returns CPA, measure for sample-wise abnormality.
"""


def get_cpa(results_c, binsize):
    x = 0
    for segment in results_c:
        x += (segment[2] - segment[1] + 1) * binsize * abs(segment[3])
    CPA = x / len(results_c) * (10**-8)
    return CPA
