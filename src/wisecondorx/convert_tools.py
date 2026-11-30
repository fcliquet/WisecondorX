# WisecondorX

import logging
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pysam
import sys

"""
Converts aligned reads file to numpy array by transforming
individual reads to counts per bin.
"""

# CRAM data series needed to count reads: FLAG, RNAME, POS, MAPQ, RNEXT, PNEXT
# (htslib SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_RNEXT | SAM_PNEXT).
# Leaving out SEQ, QUAL and the tags lets htslib skip decompressing them and
# reconstructing the sequence, so no reference FASTA is needed. The fields read
# below are the same either way, so the counts are unchanged.
CRAM_REQUIRED_FIELDS = 0x02 | 0x04 | 0x08 | 0x10 | 0x40 | 0x80

# The C counter (csrc/wcx_count.c), used when found on PATH.
WCX_COUNT = "wcx-count"


def open_reads_file(infile, reference=None):
    if infile.endswith(".bam"):
        return pysam.AlignmentFile(infile, "rb")
    if infile.endswith(".cram"):
        # The reference is optional: with only the fields above, CRAM decoding
        # never reads it. It is still passed on when given.
        return pysam.AlignmentFile(
            infile,
            "rc",
            reference_filename=reference,
            format_options=[
                "required_fields={}".format(hex(CRAM_REQUIRED_FIELDS)).encode()
            ],
        )
    logging.error(
        "Unsupported input file type. Make sure your input filename has a correct extension ( bam or cram)"
    )
    sys.exit(1)


def selected_contigs(reads_file, binsize):
    """(contig, key, n_bins) for chromosomes 1-22, X and Y, in header order.

    'chr' prefixes are dropped (any case); X is key '23', Y '24'.
    """
    keys = [str(c) for c in range(1, 25)]
    contigs = []
    for index, chr in enumerate(reads_file.references):
        chr_name = chr
        if chr_name[:3].lower() == "chr":
            chr_name = chr_name[3:]
        if chr_name not in keys and chr_name != "X" and chr_name != "Y":
            continue
        if chr_name == "X":
            chr_name = "23"
        if chr_name == "Y":
            chr_name = "24"
        n_bins = int(reads_file.lengths[index] / float(binsize) + 1)
        contigs.append((chr, chr_name, n_bins))
    return contigs


def find_counter(choice):
    """Path of wcx-count, or None for the pysam loop.

    choice: 'auto' (wcx-count if on PATH), 'c' (wcx-count, or exit) or
    'python'.
    """
    if choice == "python":
        return None
    path = shutil.which(WCX_COUNT)
    if path is None and choice == "c":
        logging.error(
            "--counter c: {} not found on PATH (build it from csrc/)".format(
                WCX_COUNT
            )
        )
        sys.exit(1)
    return path


def count_with_pysam(reads_file, contigs, binsize, normdup):
    reads_seen = 0
    reads_mapq = 0
    reads_rmdup = 0
    reads_pairf = 0
    larp = -1
    larp2 = -1
    counts_per_contig = []

    for chr, chr_name, n_bins in contigs:
        logging.info("Working at {}; processing {} bins".format(chr, n_bins))
        counts = np.zeros(n_bins, dtype=np.int32)

        for read in reads_file.fetch(chr):
            if read.is_paired:
                if not read.is_proper_pair:
                    reads_pairf += 1
                    continue
                if (
                    not normdup
                    and larp == read.pos
                    and larp2 == read.next_reference_start
                ):
                    reads_rmdup += 1
                else:
                    if read.mapping_quality >= 1:
                        location = read.pos / binsize
                        counts[int(location)] += 1
                    else:
                        reads_mapq += 1

                larp2 = read.next_reference_start
                reads_seen += 1
                larp = read.pos
            else:
                if not normdup and larp == read.pos:
                    reads_rmdup += 1
                else:
                    if read.mapping_quality >= 1:
                        location = read.pos / binsize
                        counts[int(location)] += 1
                    else:
                        reads_mapq += 1

                reads_seen += 1
                larp = read.pos

        counts_per_contig.append(counts)

    filters = {
        "filter_rmdup": reads_rmdup,
        "filter_mapq": reads_mapq,
        "pre_retro": reads_seen,
        "pair_fail": reads_pairf,
    }
    return counts_per_contig, filters


def count_with_wcx_count(counter, args, contigs):
    cpus = max(1, int(getattr(args, "cpus", 1) or 1))
    logging.info("Counting with {} ({} thread(s))".format(counter, cpus))
    with tempfile.TemporaryDirectory(prefix="wcx-count-") as tmp:
        outfile = os.path.join(tmp, "bins.i32")
        cmd = [counter, "-@", str(cpus)]
        if args.normdup:
            cmd.append("-d")
        if getattr(args, "reference", None):
            cmd += ["-T", args.reference]
        # repr() round-trips the float exactly, so C divides by the same value
        # "--": GNU getopt would otherwise read a later argument that starts
        # with "-" as an option
        cmd += ["--", args.infile, repr(float(args.binsize)), outfile]
        cmd += [chr for chr, _, _ in contigs]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            logging.error(
                "{} failed (exit {}): {}".format(
                    counter, res.returncode, res.stderr.strip()
                )
            )
            sys.exit(1)
        lines = [ln.split("\t") for ln in res.stdout.splitlines()]
        all_bins = np.fromfile(outfile, dtype=np.int32)

    counted = [(f[1], int(f[2])) for f in lines if f[0] == "contig"]
    expected = [(chr, n_bins) for chr, _, n_bins in contigs]
    counters = [f for f in lines if f[0] == "counters"]
    if counted != expected or len(counters) != 1:
        logging.error("{}: unexpected output {!r}".format(counter, res.stdout))
        sys.exit(1)
    if all_bins.size != sum(n for _, n in counted):
        logging.error("{}: wrong number of bins written".format(counter))
        sys.exit(1)

    counts_per_contig = []
    offset = 0
    for _, n_bins in counted:
        counts_per_contig.append(all_bins[offset : offset + n_bins].copy())
        offset += n_bins
    seen, mapq, rmdup, pairf = (int(v) for v in counters[0][1:5])
    filters = {
        "filter_rmdup": rmdup,
        "filter_mapq": mapq,
        "pre_retro": seen,
        "pair_fail": pairf,
    }
    return counts_per_contig, filters


def convert_reads(args):
    bins_per_chr = dict()
    for chr in range(1, 25):
        bins_per_chr[str(chr)] = None

    logging.info("Importing data ...")

    reads_file = open_reads_file(args.infile, getattr(args, "reference", None))
    contigs = selected_contigs(reads_file, args.binsize)
    counter = find_counter(getattr(args, "counter", "auto"))

    logging.info("Converting aligned reads ... This might take a while ...")

    if counter is None:
        counts_per_contig, filters = count_with_pysam(
            reads_file, contigs, args.binsize, args.normdup
        )
    else:
        counts_per_contig, filters = count_with_wcx_count(
            counter, args, contigs
        )

    reads_kept = 0
    for (_, chr_name, _), counts in zip(contigs, counts_per_contig):
        bins_per_chr[chr_name] = counts
        # Sum in int64 and keep a Python int: `sum(counts)` stays np.int32
        # under numpy 2 and wraps above ~2.1 billion kept reads.
        reads_kept += int(counts.sum(dtype=np.int64))

    qual_info = {
        "mapped": reads_file.mapped,
        "unmapped": reads_file.unmapped,
        "no_coordinate": reads_file.nocoordinate,
        "filter_rmdup": filters["filter_rmdup"],
        "filter_mapq": filters["filter_mapq"],
        "pre_retro": filters["pre_retro"],
        "post_retro": reads_kept,
        "pair_fail": filters["pair_fail"],
    }
    return bins_per_chr, qual_info
