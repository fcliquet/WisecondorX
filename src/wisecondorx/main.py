#!/usr/bin/env python3

import argparse
import logging
import os
import sys
import warnings

import numpy as np

from wisecondorx.convert_tools import convert_reads
from wisecondorx.newref_control import (
    tool_newref_prep,
    tool_newref_main,
    tool_newref_merge,
)
from wisecondorx.newref_tools import train_gender_model, get_mask
from wisecondorx.overall_tools import gender_correct, scale_sample
from wisecondorx.ref_qc import qc_reference
from wisecondorx.predict_control import normalize, get_post_processed_result
from wisecondorx.predict_output import generate_output_tables, exec_write_plots
from wisecondorx.predict_tools import (
    log_trans,
    exec_cbs,
    apply_blacklist,
    predict_gender,
    resegment_aberrations,
    resegment_all_segments,
)


def tool_convert(args):
    logging.info("Starting conversion")

    sample, qual_info = convert_reads(args)
    np.savez_compressed(
        args.outfile, binsize=args.binsize, sample=sample, quality=qual_info
    )

    logging.info("Finished conversion")


def tool_newref(args):
    logging.info("Creating new reference")

    if args.yfrac is not None:
        if args.yfrac < 0 or args.yfrac > 1:
            logging.critical(
                "Parameter --yfrac should be a positive number lower than or equal to 1"
            )
            sys.exit()

    split_path = list(os.path.split(args.outfile))
    if split_path[-1][-4:] == ".npz":
        split_path[-1] = split_path[-1][:-4]
    base_path = os.path.join(split_path[0], split_path[1])

    args.basepath = base_path
    args.prepfile = "{}_prep.npz".format(base_path)
    args.prepdatafile = "{}_prep_data.npy".format(base_path)
    args.prepreducedfile = "{}_prep_data_reduced.npy".format(base_path)

    samples = []
    logging.info("Importing data ...")
    for infile in args.infiles:
        logging.info("Loading: {}".format(infile))
        npzdata = np.load(infile, encoding="latin1", allow_pickle=True)
        sample = npzdata["sample"].item()
        binsize = int(npzdata["binsize"])
        logging.info("Binsize: {}".format(int(binsize)))
        samples.append(scale_sample(sample, binsize, args.binsize))

    samples = np.array(samples)
    genders, trained_cutoff = train_gender_model(args, samples)

    if genders.count("F") < 5 and args.nipt:
        logging.warning(
            "A NIPT reference should have at least 5 female feti samples. Removing --nipt flag."
        )
        args.nipt = False
    if not args.nipt:
        for i, sample in enumerate(samples):
            samples[i] = gender_correct(sample, genders[i])

    total_mask, bins_per_chr = get_mask(samples)
    if genders.count("F") > 4:
        mask_F, _ = get_mask(samples[np.array(genders) == "F"])
        total_mask = total_mask & mask_F
    if genders.count("M") > 4 and not args.nipt:
        mask_M, _ = get_mask(samples[np.array(genders) == "M"])
        total_mask = total_mask & mask_M

    outfiles = []
    if len(genders) > 9:
        logging.info("Starting autosomal reference creation ...")
        args.tmpoutfile = "{}.tmp.A.npz".format(args.basepath)
        outfiles.append(args.tmpoutfile)
        tool_newref_prep(args, samples, "A", total_mask, bins_per_chr)
        logging.info("This might take a while ...")
        tool_newref_main(args, args.cpus)
    else:
        logging.critical(
            "Provide at least 10 samples to enable the generation of a reference."
        )
        sys.exit()

    if genders.count("F") > 4:
        logging.info("Starting female gonosomal reference creation ...")
        args.tmpoutfile = "{}.tmp.F.npz".format(args.basepath)
        outfiles.append(args.tmpoutfile)
        tool_newref_prep(
            args, samples[np.array(genders) == "F"], "F", total_mask, bins_per_chr
        )
        logging.info("This might take a while ...")
        tool_newref_main(args, args.cpus)
    else:
        logging.warning(
            "Provide at least 5 female samples to enable normalization of female gonosomes."
        )

    if not args.nipt:
        if genders.count("M") > 4:
            logging.info("Starting male gonosomal reference creation ...")
            args.tmpoutfile = "{}.tmp.M.npz".format(args.basepath)
            outfiles.append(args.tmpoutfile)
            tool_newref_prep(
                args, samples[np.array(genders) == "M"], "M", total_mask, bins_per_chr
            )
            tool_newref_main(args, args.cpus)
        else:
            logging.warning(
                "Provide at least 5 male samples to enable normalization of male gonosomes."
            )

    tool_newref_merge(args, outfiles, trained_cutoff)

    logging.info("Running QC on the newly created reference...")
    qc_reference(args.outfile)

    logging.info("Finished creating reference")


def _remap_autosomal_to_gender_mask(
    mask_auto, mask_gender_auto,
    results_r, results_z, results_w, ref_sizes,
):
    """Remap autosomal normalization results from autosomal mask space to the
    gender-specific mask's autosomal portion.

    The autosomal reference uses ``mask`` (built from all samples), while the
    gender-specific reference uses ``mask.M`` or ``mask.F`` (built from only
    male or female samples).  Their autosomal portions can differ because
    the CV filter is applied independently to each cohort, so slightly
    different bins pass.  When the autosomal results are concatenated with the
    gonosomal results and later inflated using the gender-specific mask,
    any mismatch causes a positional shift that assigns wrong values to bins
    downstream of the first discrepancy.

    This function builds a genome-position lookup so that each bin in the
    gender autosomal mask receives the correct value from the autosomal
    results array.  Bins present in the gender mask but absent from the
    autosomal mask are set to zero (no normalization data available).
    """
    auto_positions = np.where(mask_auto)[0]
    gender_auto_positions = np.where(mask_gender_auto)[0]

    # Map genome position → index in the autosomal results array
    genome_to_idx = np.full(len(mask_auto), -1, dtype=np.int64)
    genome_to_idx[auto_positions] = np.arange(len(auto_positions))

    mapped = genome_to_idx[gender_auto_positions]
    valid = mapped >= 0

    remapped = []
    for arr in (results_r, results_z, results_w, ref_sizes):
        out = np.zeros(len(gender_auto_positions), dtype=arr.dtype)
        out[valid] = arr[mapped[valid]]
        remapped.append(out)

    return tuple(remapped)


def _as_null_ratio_matrix(null_ratios):
    """Null ratios as a float matrix (bins x null samples). References store a
    2D float array; a ragged object array is padded with NaN."""
    if null_ratios.dtype != object:
        return np.asarray(null_ratios, dtype=float).reshape(len(null_ratios), -1)
    width = max((len(x) for x in null_ratios), default=0)
    out = np.full((len(null_ratios), width), np.nan)
    for i, x in enumerate(null_ratios):
        out[i, : len(x)] = x
    return out


def _null_ratios_per_bin(
    mask_auto, mask_gender, null_ratios_aut, null_ratios_gender,
    ref_sizes, minrefbins, bins_per_chr,
):
    """Null ratios for every bin of the genome, one matrix per chromosome
    (bins x null samples).

    Rows follow the gender mask: its autosomal bins take the autosomal null
    ratios (remapped through genome positions, as for the other results, see
    ``_remap_autosomal_to_gender_mask``), its gonosomal bins the gender
    reference's. The two references may hold different numbers of null
    samples, so the narrower one is padded with NaN. Rows are NaN where there
    is no information: masked bins, autosomal bins missing from the autosomal
    mask, and bins with fewer than ``minrefbins`` reference bins.
    ``get_z_score`` ignores NaN, and those bins have a ratio of 0, so it skips
    them anyway; up to 2.3.1 they held 0, [] or per-bin Python lists.

    Also returns whether 2.3.1 summed these null ratios sequentially. It built
    them with ``np.array([row lists], dtype=object)``: when every row had the
    same length (both references with as many null samples, and no autosomal
    bin missing from the autosomal mask) that is a 2D object array, whose
    sums are sequential Python additions; otherwise a 1D array of lists,
    later stacked into floats and summed pairwise. ``get_z_score`` follows
    the same order, so the z-scores stay bit-identical.
    """
    aut = _as_null_ratio_matrix(null_ratios_aut)
    mask_gender_auto = mask_gender[: len(mask_auto)]
    gender_auto_count = int(np.sum(mask_gender_auto))
    gon = _as_null_ratio_matrix(null_ratios_gender)[gender_auto_count:]

    genome_to_idx = np.full(len(mask_auto), -1, dtype=np.int64)
    genome_to_idx[np.flatnonzero(mask_auto)] = np.arange(int(np.sum(mask_auto)))
    positions = np.flatnonzero(mask_gender)  # genome position of each result row
    mapped = genome_to_idx[positions[:gender_auto_count]]
    valid = mapped >= 0

    out = np.full((len(mask_gender), max(aut.shape[1], gon.shape[1])), np.nan)
    out[positions[:gender_auto_count][valid], : aut.shape[1]] = aut[mapped[valid]]
    out[positions[gender_auto_count:], : gon.shape[1]] = gon
    too_few_refs = ref_sizes[: len(positions)] < minrefbins
    out[positions[: len(too_few_refs)][too_few_refs]] = np.nan

    sequential = bool(valid.all()) and aut.shape[1] == gon.shape[1]
    bounds = np.concatenate(([0], np.cumsum(bins_per_chr)))
    per_chr = [out[bounds[c] : bounds[c + 1]] for c in range(len(bins_per_chr))]
    return per_chr, sequential


def tool_test(args):
    logging.info("Starting CNA prediction")

    if not args.bed and not args.plot:
        logging.critical(
            "No output format selected. "
            "Select at least one of the supported output formats (--bed, --plot)"
        )
        sys.exit()

    if args.zscore <= 0:
        logging.critical("Parameter --zscore should be a strictly positive number")
        sys.exit()

    if args.beta is not None:
        if args.beta <= 0 or args.beta > 1:
            logging.critical(
                "Parameter --beta should be a strictly positive number lower than or equal to 1"
            )
            sys.exit()

    if args.alpha <= 0 or args.alpha > 1:
        logging.critical(
            "Parameter --alpha should be a strictly positive number lower than or equal to 1"
        )
        sys.exit()

    logging.info("Importing data ...")
    ref_file = np.load(args.reference, encoding="latin1", allow_pickle=True)
    sample_file = np.load(args.infile, encoding="latin1", allow_pickle=True)

    sample = sample_file["sample"].item()
    n_reads = sum([sum(sample[x]) for x in sample.keys()])

    sample = scale_sample(
        sample, int(sample_file["binsize"].item()), int(ref_file["binsize"])
    )

    gender = predict_gender(sample, ref_file["trained_cutoff"])
    if not ref_file["is_nipt"]:
        if args.gender:
            gender = args.gender
        sample = gender_correct(sample, gender)
        ref_gender = gender
    else:
        if args.gender:
            gender = args.gender
        ref_gender = "F"

    logging.info("Normalizing autosomes ...")

    results_r, results_z, results_w, ref_sizes, m_lr, m_z, optimal_cutoff = normalize(
        args, sample, ref_file, "A"
    )

    if not ref_file["is_nipt"]:
        if not ref_file["has_male"] and gender == "M":
            logging.warning(
                "This sample is male, whilst the reference is created with fewer than 5 males. "
                "The female gonosomal reference will be used for X predictions. Note that these might "
                "not be accurate. If the latter is desired, create a new reference and include more "
                "male samples."
            )
            ref_gender = "F"

        elif not ref_file["has_female"] and gender == "F":
            logging.warning(
                "This sample is female, whilst the reference is created with fewer than 5 females. "
                "The male gonosomal reference will be used for XY predictions. Note that these might "
                "not be accurate. If the latter is desired, create a new reference and include more "
                "female samples."
            )
            ref_gender = "M"

    logging.info("Normalizing gonosomes ...")

    # Remap autosomal results from autosomal mask space to the gender-specific
    # mask's autosomal portion. The autosomal reference (mask, indexes, distances)
    # is built from ALL samples, while the gender-specific reference (mask.M/F) is
    # built from only male/female samples. Their autosomal masks can differ slightly
    # (different bins pass the CV filter), causing a misalignment when results are
    # concatenated and later inflated using the gender-specific mask.
    mask_auto = ref_file["mask"]
    mask_gender = ref_file["mask.{}".format(ref_gender)]
    auto_len = len(mask_auto)
    mask_gender_auto = mask_gender[:auto_len]

    n_diff = int(np.sum(mask_auto != mask_gender_auto))
    if n_diff > 0:
        logging.info(
            "Remapping %d autosomal bins between autosomal and %s mask",
            n_diff, ref_gender,
        )
        results_r, results_z, results_w, ref_sizes = _remap_autosomal_to_gender_mask(
            mask_auto, mask_gender_auto,
            results_r, results_z, results_w, ref_sizes,
        )

    results_r_2, results_z_2, results_w_2, ref_sizes_2, _, _, _ = normalize(
        args, sample, ref_file, ref_gender, optimal_cutoff=optimal_cutoff
    )

    rem_input = {
        "args": args,
        "wd": str(os.path.dirname(os.path.realpath(__file__))),
        "binsize": int(ref_file["binsize"]),
        "n_reads": n_reads,
        "ref_gender": ref_gender,
        "gender": gender,
        "mask": ref_file["mask.{}".format(ref_gender)],
        "bins_per_chr": ref_file["bins_per_chr.{}".format(ref_gender)],
        "masked_bins_per_chr": ref_file["masked_bins_per_chr.{}".format(ref_gender)],
        "masked_bins_per_chr_cum": ref_file[
            "masked_bins_per_chr_cum.{}".format(ref_gender)
        ],
    }

    # Null ratios are read after both normalisations, so they are not held in
    # memory during them.
    null_ratios_aut = ref_file["null_ratios"]
    null_ratios_gender = ref_file["null_ratios.{}".format(ref_gender)]

    del ref_file

    results_r = np.append(results_r, results_r_2)
    results_z = np.append(results_z, results_z_2) - m_z
    results_w = np.append(
        results_w * np.nanmean(results_w_2), results_w_2 * np.nanmean(results_w)
    )
    results_w = results_w / np.nanmean(results_w)

    if np.isnan(results_w).any() or np.isinf(results_w).any():
        logging.warning(
            "Non-numeric values found in weights -- reference too small. Circular binary segmentation and z-scoring will be unweighted"
        )
        results_w = np.ones(len(results_w))

    ref_sizes = np.append(ref_sizes, ref_sizes_2)

    results = {
        "results_r": results_r,
        "results_z": results_z,
        "results_w": results_w,
    }

    for result in results.keys():
        results[result] = get_post_processed_result(
            args, results[result], ref_sizes, rem_input
        )

    results["results_nr"], results["results_nr_sequential"] = _null_ratios_per_bin(
        mask_auto, rem_input["mask"], null_ratios_aut, null_ratios_gender,
        ref_sizes, args.minrefbins, rem_input["bins_per_chr"],
    )
    del null_ratios_aut, null_ratios_gender

    log_trans(results, m_lr, fix_zero_bins=getattr(args, "fix_zero_bins", False))

    if args.blacklist:
        logging.info("Applying blacklist ...")
        apply_blacklist(rem_input, results)

    logging.info("Executing circular binary segmentation ...")

    results["results_c"] = exec_cbs(rem_input, results)

    if getattr(args, "resegment_all", False):
        logging.info("Re-segmenting ALL segments for embedded events ...")
        nested = resegment_all_segments(
            rem_input, results, min_bins=args.resegment_min_bins
        )
        if nested:
            logging.info("Found {} nested event(s)".format(len(nested)))
            results["results_c"].extend(nested)
            results["results_c"].sort(key=lambda s: (s[0], s[1]))
    elif getattr(args, "resegment", False):
        logging.info("Re-segmenting aberrant regions for nested events ...")
        nested = resegment_aberrations(
            rem_input, results, min_bins=args.resegment_min_bins
        )
        if nested:
            logging.info("Found {} nested event(s)".format(len(nested)))
            results["results_c"].extend(nested)
            results["results_c"].sort(key=lambda s: (s[0], s[1]))

    if args.bed:
        logging.info("Writing tables ...")
        generate_output_tables(rem_input, results)

    if args.plot:
        logging.info("Writing plots ...")
        exec_write_plots(rem_input, results)

    logging.info("Finished prediction")


def output_gender(args):
    ref_file = np.load(args.reference, encoding="latin1", allow_pickle=True)
    sample_file = np.load(args.infile, encoding="latin1", allow_pickle=True)
    gender = predict_gender(sample_file["sample"].item(), ref_file["trained_cutoff"])
    if gender == "M":
        print("male")
    else:
        print("female")


def main():
    warnings.filterwarnings("ignore")

    parser = argparse.ArgumentParser(description="WisecondorX")
    parser.add_argument(
        "--loglevel",
        type=str,
        default="INFO",
        choices=["info", "warning", "debug", "error", "critical"],
    )
    subparsers = parser.add_subparsers()

    parser_convert = subparsers.add_parser(
        "convert",
        description="Convert and filter a aligned reads to .npz",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser_convert.add_argument(
        "infile", type=str, help="aligned reads input for conversion"
    )
    parser_convert.add_argument("outfile", type=str, help="Output .npz file")
    parser_convert.add_argument(
        "-r",
        "--reference",
        type=str,
        help="Fasta reference for CRAM input (optional: only the fields needed for counting are decoded, which does not need the reference)",
    )
    parser_convert.add_argument(
        "--binsize", type=float, default=5e3, help="Bin size (bp)"
    )
    parser_convert.add_argument(
        "--normdup", action="store_true", help="Do not remove duplicates"
    )
    parser_convert.add_argument(
        "--counter",
        choices=["auto", "c", "python"],
        default="auto",
        help="Read counter: 'c' is wcx-count (built from csrc/, much faster), "
        "'python' the pysam loop; 'auto' uses wcx-count when it is on PATH. "
        "Both give identical counts",
    )
    parser_convert.add_argument(
        "--cpus",
        type=int,
        default=1,
        help="Decompression threads for wcx-count (the pysam loop uses one)",
    )
    parser_convert.set_defaults(func=tool_convert)

    parser_newref = subparsers.add_parser(
        "newref",
        description="Create a new reference using healthy reference samples",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser_newref.add_argument(
        "infiles",
        type=str,
        nargs="+",
        help="Path to all reference data files (e.g. path/to/reference/*.npz)",
    )
    parser_newref.add_argument(
        "outfile",
        type=str,
        help="Path and filename for the reference output (e.g. path/to/myref.npz)",
    )
    parser_newref.add_argument(
        "--nipt",
        action="store_true",
        help="Use flag for NIPT (e.g. path/to/reference/*.npz)",
    )
    parser_newref.add_argument(
        "--yfrac",
        type=float,
        default=None,
        help="Use to manually set the y read fraction cutoff, which defines gender",
    )
    parser_newref.add_argument(
        "--plotyfrac",
        type=str,
        default=None,
        help="Path to yfrac .png plot for --yfrac optimization (e.g. path/to/plot.png); software will stop after plotting after which --yfrac can be set manually",
    )
    parser_newref.add_argument(
        "--refsize",
        type=int,
        default=300,
        help="Amount of reference locations per target",
    )
    parser_newref.add_argument(
        "--binsize",
        type=int,
        default=1e5,
        help="Scale samples to this binsize, multiples of existing binsize only",
    )
    parser_newref.add_argument(
        "--cpus", type=int, default=1, help="Use multiple cores to find reference bins"
    )
    parser_newref.add_argument(
        "--chunk-size",
        type=int,
        default=50000,
        dest="chunk_size",
        help="Number of bins per processing chunk (controls peak RAM)",
    )
    parser_newref.add_argument(
        "--n-components",
        type=int,
        default=30,
        dest="n_components",
        help="PCA components for KNN dimensionality reduction",
    )
    parser_newref.add_argument(
        "--pcacomp",
        type=int,
        default=5,
        help="PCA components for between-sample normalization",
    )
    parser_newref.set_defaults(func=tool_newref)

    parser_gender = subparsers.add_parser(
        "gender",
        description="Returns the gender of a .npz resulting from convert, "
        "based on a Gaussian mixture model trained during the newref phase",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser_gender.add_argument("infile", type=str, help=".npz input file")
    parser_gender.add_argument(
        "reference", type=str, help="Reference .npz, as previously created with newref"
    )
    parser_gender.set_defaults(func=output_gender)

    parser_test = subparsers.add_parser(
        "predict",
        description="Find copy number aberrations",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser_test.add_argument("infile", type=str, help=".npz input file")
    parser_test.add_argument(
        "reference", type=str, help="Reference .npz, as previously created with newref"
    )
    parser_test.add_argument(
        "outid",
        type=str,
        help="Basename (w/o extension) of output files (paths are allowed, e.g. path/to/ID_1)",
    )
    parser_test.add_argument(
        "--minrefbins",
        type=int,
        default=150,
        help="Minimum amount of sensible reference bins per target bin.",
    )
    parser_test.add_argument(
        "--maskrepeats",
        type=int,
        default=5,
        help="Regions with distances > mean + sd * 3 will be masked. Number of masking cycles.",
    )
    parser_test.add_argument(
        "--alpha",
        type=float,
        default=1e-4,
        help="p-value cut-off for calling a CBS breakpoint.",
    )
    parser_test.add_argument(
        "--zscore",
        type=float,
        default=5,
        help="z-score cut-off for aberration calling.",
    )
    parser_test.add_argument(
        "--beta",
        type=float,
        default=None,
        help="When beta is given, --zscore is ignored and a ratio cut-off is used to call aberrations. Beta is a number between 0 (liberal) and 1 (conservative) and is optimally close to the purity.",
    )
    parser_test.add_argument(
        "--blacklist",
        type=str,
        default=None,
        help="Blacklist that masks regions in output, structure of header-less "
        "file: chr...(/t)startpos(/t)endpos(/n)",
    )
    parser_test.add_argument(
        "--gender",
        type=str,
        choices=["F", "M"],
        help="Force WisecondorX to analyze this case as a male (M) or a female (F)",
    )
    parser_test.add_argument(
        "--ylim",
        type=str,
        default="def",
        help="y-axis limits for plotting. e.g. [-2,2]",
    )
    parser_test.add_argument(
        "--bed",
        action="store_true",
        help="Outputs tab-delimited .bed files, containing the most important information",
    )
    parser_test.add_argument("--plot", action="store_true", help="Outputs .png plots")
    parser_test.add_argument(
        "--cairo",
        action="store_true",
        help="Uses cairo bitmap type for plotting. Might be necessary for certain setups.",
    )
    parser_test.add_argument(
        "--add-plot-title",
        action="store_true",
        help="Add the output name as plot title",
    )
    parser_test.add_argument(
        "--fix-zero-bins",
        action="store_true",
        help="Replace zero-coverage bins with floor value (-20.0 log2) instead of masking. "
        "Enables detection of homozygous deletions in germline samples.",
    )
    parser_test.add_argument(
        "--resegment",
        action="store_true",
        help="Re-run CBS on aberrant segments to detect nested events (e.g. focal "
        "deletion inside a mosaic arm-level gain).",
    )
    parser_test.add_argument(
        "--resegment-all",
        action="store_true",
        dest="resegment_all",
        help="Re-run CBS on ALL segments (not just aberrant ones) to detect embedded "
        "events. This catches CNVs inside large neutral segments that the initial "
        "CBS pass missed (e.g. a small duplication buried in a multi-Mb segment). "
        "Implies --resegment.",
    )
    parser_test.add_argument(
        "--resegment-min-bins",
        type=int,
        default=3,
        dest="resegment_min_bins",
        help="Minimum number of bins for a nested sub-segment to be reported.",
    )
    parser_test.add_argument(
        "--resegment-alpha",
        type=float,
        default=None,
        dest="resegment_alpha",
        help="CBS alpha for the resegment pass. Defaults to --alpha value. "
        "Use a higher value (e.g. 0.01) for more sensitive detection of "
        "small embedded events within large segments.",
    )
    parser_test.add_argument(
        "--gap-size",
        type=int,
        default=2000000,
        dest="gap_size",
        help="Split CBS segments at NaN gaps larger than this size (in bp). "
        "Lower values (e.g. 100000) help detect CNVs adjacent to poorly-covered regions "
        "but increase segment count.",
    )
    parser_test.add_argument(
        "--seed", type=int, default=None, help="Seed for segmentation algorithm"
    )
    parser_test.add_argument(
        "--regions",
        type=str,
        default=None,
        help="List of regions to be marked on the output plot, structure of header-less "
        "file: chr...(/t)startpos(/t)endpos(/n)name. If not given, no regions will be marked.",
    )
    parser_test.set_defaults(func=tool_test)

    args = parser.parse_args(sys.argv[1:])

    logging.basicConfig(
        format="[%(levelname)s - %(asctime)s]: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        level=getattr(logging, args.loglevel.upper(), None),
    )
    logging.debug("args are: {}".format(args))
    args.func(args)


if __name__ == "__main__":
    main()
