"""Frozen copy of WisecondorX 2.3.1's predict normalisation and z-scoring.

The oracle for tests/test_predict_equality.py: the vectorised code in
src/wisecondorx must give bit-identical results. Copied verbatim from v2.3.1
(`30099fd`): predict_control.normalize and get_post_processed_result;
predict_tools.get_optimal_cutoff, normalize_repeat, _normalize_once,
get_weights and inflate_results; main._remap_null_ratios;
overall_tools.get_z_score. `null_ratios_2_3_1` reproduces the null-ratio
steps of main.tool_test.
Do not edit.
"""

import math

import numpy as np
import pandas as pd
from scipy.stats import norm

# Unchanged since 2.3.1, so taken from the package.
from wisecondorx.predict_tools import coverage_normalize_and_mask, project_pc


def normalize(args, sample, ref_file, ref_gender):
    if ref_gender == "A":
        ap = ""
        cp = 0
        ct = 0
    else:
        ap = ".{}".format(ref_gender)
        cp = 22
        ct = ref_file["masked_bins_per_chr_cum{}".format(ap)][cp - 1]

    sample = coverage_normalize_and_mask(sample, ref_file, ap)
    sample = project_pc(sample, ref_file, ap)
    results_w = get_weights(ref_file, ap)[ct:]
    optimal_cutoff = get_optimal_cutoff(ref_file, args.maskrepeats)
    results_z, results_r, ref_sizes, m_lr, m_z = normalize_repeat(
        sample, ref_file, optimal_cutoff, ct, cp, ap
    )

    return results_r, results_z, results_w, ref_sizes, m_lr, m_z


def get_optimal_cutoff(ref_file, repeats):
    distances = ref_file["distances"]
    cutoff = float("inf")
    for i in range(0, repeats):
        mask = distances < cutoff
        average = np.average(distances[mask])
        stddev = np.std(distances[mask])
        cutoff = average + 3 * stddev
    return cutoff


def normalize_repeat(test_data, ref_file, optimal_cutoff, ct, cp, ap):
    results_z = None
    results_r = None
    ref_sizes = None
    test_copy = np.copy(test_data)
    for i in range(3):
        results_z, results_r, ref_sizes = _normalize_once(
            test_data, test_copy, ref_file, optimal_cutoff, ct, cp, ap
        )

        test_copy[ct:][np.abs(results_z) >= norm.ppf(0.99)] = -1
    m_lr = np.nanmedian(np.log2(results_r))
    m_z = np.nanmedian(results_z)

    return results_z, results_r, ref_sizes, m_lr, m_z


def _normalize_once(test_data, test_copy, ref_file, optimal_cutoff, ct, cp, ap):
    masked_bins_per_chr = ref_file["masked_bins_per_chr{}".format(ap)]
    masked_bins_per_chr_cum = ref_file["masked_bins_per_chr_cum{}".format(ap)]
    results_z = np.zeros(masked_bins_per_chr_cum[-1])[ct:]
    results_r = np.zeros(masked_bins_per_chr_cum[-1])[ct:]
    ref_sizes = np.zeros(masked_bins_per_chr_cum[-1])[ct:]
    indexes = ref_file["indexes{}".format(ap)]
    distances = ref_file["distances{}".format(ap)]

    i = ct
    i2 = 0
    for chr in list(range(len(masked_bins_per_chr)))[cp:]:
        start = masked_bins_per_chr_cum[chr] - masked_bins_per_chr[chr]
        end = masked_bins_per_chr_cum[chr]
        chr_data = np.concatenate(
            (
                test_copy[: masked_bins_per_chr_cum[chr] - masked_bins_per_chr[chr]],
                test_copy[masked_bins_per_chr_cum[chr] :],
            )
        )

        for index in indexes[start:end]:
            ref_data = chr_data[index[distances[i] < optimal_cutoff]]
            ref_data = ref_data[ref_data >= 0]
            ref_stdev = np.std(ref_data)
            results_z[i2] = (test_data[i] - np.mean(ref_data)) / ref_stdev
            results_r[i2] = test_data[i] / np.median(ref_data)
            ref_sizes[i2] = ref_data.shape[0]
            i += 1
            i2 += 1

    return results_z, results_r, ref_sizes


def get_weights(ref_file, ap):
    inverse_weights = [np.mean(np.sqrt(x)) for x in ref_file["distances{}".format(ap)]]
    weights = np.array([1 / x for x in inverse_weights])
    return weights


def inflate_results(results, rem_input):
    temp = [0 for x in rem_input["mask"]]
    j = 0
    for i, val in enumerate(rem_input["mask"]):
        if val:
            temp[i] = results[j]
            j += 1
    return temp


def get_post_processed_result(args, result, ref_sizes, rem_input):
    ref_sizes = ref_sizes[: len(result)]
    infinite_mask = ref_sizes < args.minrefbins
    result[infinite_mask[: len(result)]] = 0
    inflated_results = inflate_results(result, rem_input)

    final_results = []
    for chr in range(len(rem_input["bins_per_chr"])):
        chr_data = inflated_results[
            sum(rem_input["bins_per_chr"][:chr]) : sum(
                rem_input["bins_per_chr"][: chr + 1]
            )
        ]
        final_results.append(chr_data)

    return final_results


def _remap_null_ratios(mask_auto, mask_gender_auto, null_ratios_aut):
    """Remap autosomal null ratios from autosomal mask space to the
    gender-specific mask's autosomal portion (same logic as above but
    for the object array of per-bin null-ratio lists)."""
    auto_positions = np.where(mask_auto)[0]
    gender_auto_positions = np.where(mask_gender_auto)[0]

    genome_to_idx = np.full(len(mask_auto), -1, dtype=np.int64)
    genome_to_idx[auto_positions] = np.arange(len(auto_positions))

    mapped = genome_to_idx[gender_auto_positions]

    remapped = np.empty(len(gender_auto_positions), dtype=object)
    for i, idx in enumerate(mapped):
        if idx >= 0:
            remapped[i] = null_ratios_aut[idx]
        else:
            remapped[i] = np.array([])
    return remapped


def get_z_score(results_c, results):
    results_nr, results_r, results_w = (
        results["results_nr"],
        results["results_r"],
        results["results_w"],
    )
    zs = []
    for segment in results_c:
        segment_nr = results_nr[segment[0]][segment[1] : segment[2]]
        segment_rr = results_r[segment[0]][segment[1] : segment[2]]
        segment_nr = [
            segment_nr[i] for i in range(len(segment_nr)) if segment_rr[i] != 0
        ]
        for i in range(len(segment_nr)):
            for ii in range(len(segment_nr[i])):
                if not np.isfinite(segment_nr[i][ii]):
                    segment_nr[i][ii] = np.nan
        segment_w = results_w[segment[0]][segment[1] : segment[2]]
        segment_w = [segment_w[i] for i in range(len(segment_w)) if segment_rr[i] != 0]
        if len(segment_nr) == 0:
            zs.append("nan")
            continue
        try:
            segment_nr_arr = np.vstack(segment_nr)
        except ValueError:
            zs.append("nan")
            continue
        null_segments = [
            np.ma.average(np.ma.masked_array(x, pd.isnull(x)), weights=segment_w)
            for x in segment_nr_arr.T
        ]
        null_mean = np.ma.mean([x for x in null_segments if np.isfinite(x)])
        null_sd = np.ma.std([x for x in null_segments if np.isfinite(x)])
        z = (segment[3] - null_mean) / null_sd
        z = min(z, 1000)
        z = max(z, -1000)
        if math.isnan(null_mean) or math.isnan(null_sd):
            z = "nan"
        zs.append(z)
    return zs


def null_ratios_2_3_1(args, mask_auto, mask_gender_auto, null_ratios_aut_per_bin,
                      null_ratios_gender, ref_sizes, rem_input):
    """The null-ratio steps of main.tool_test in 2.3.1, in order."""
    gender_auto_count = int(np.sum(mask_gender_auto))
    null_ratios_gon_per_bin = null_ratios_gender[gender_auto_count:]
    n_diff = int(np.sum(mask_auto != mask_gender_auto))
    if n_diff > 0:
        null_ratios_aut_remapped = _remap_null_ratios(
            mask_auto, mask_gender_auto, null_ratios_aut_per_bin,
        )
    else:
        null_ratios_aut_remapped = null_ratios_aut_per_bin
    null_ratios = np.array([x.tolist() for x in null_ratios_aut_remapped] + [x.tolist() for x in null_ratios_gon_per_bin], dtype=object)
    return get_post_processed_result(args, null_ratios, ref_sizes, rem_input)
