# WisecondorX

from wisecondorx.predict_tools import (
    coverage_normalize_and_mask,
    project_pc,
    get_optimal_cutoff,
    get_weights,
    normalize_repeat,
    inflate_results,
)

"""
Control function that executes following
normalization strategies:
- coverage normalization
- between-sample normalization
- within-sample normalization
"""


def normalize(args, sample, ref_file, ref_gender, optimal_cutoff=None):
    """Normalise one sub-reference ("A", "F" or "M"). Returns results_r,
    results_z, results_w, ref_sizes, m_lr, m_z and the reference-distance
    cutoff, which the gonosomal pass can take from the autosomal one."""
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

    # NpzFile decompresses a member on every access: read each array once.
    distances = ref_file["distances{}".format(ap)]
    results_w = get_weights(distances)[ct:]
    # The cutoff always comes from the autosomal distances (upstream
    # behaviour), so the autosomal pass computes it and the gonosomal pass
    # reuses it. Computed before `indexes` is read, to keep the peak lower.
    if optimal_cutoff is None:
        optimal_cutoff = get_optimal_cutoff(
            distances if ap == "" else ref_file["distances"], args.maskrepeats
        )
    indexes = ref_file["indexes{}".format(ap)]
    results_z, results_r, ref_sizes, m_lr, m_z = normalize_repeat(
        sample,
        indexes,
        distances,
        ref_file["masked_bins_per_chr{}".format(ap)],
        ref_file["masked_bins_per_chr_cum{}".format(ap)],
        optimal_cutoff,
        ct,
        cp,
    )

    return results_r, results_z, results_w, ref_sizes, m_lr, m_z, optimal_cutoff


"""
Function processes a result (e.g. results_r)
to an easy-to-interpret format. Bins without
information are set to 0.
"""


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
