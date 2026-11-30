"""Equality harness: `convert` must give exactly what v2.1.2 gave.

Synthetic BAM and CRAM files cover the edge cases of the counting rules
(see the quirks listed in convert_tools.convert_reads). The v2.1.2 code
(tests/legacy_convert_v2_1_2.py) reads each file with the reference FASTA;
the current code reads CRAMs with the FASTA out of reach, to prove it is not
needed. Bin counts, filter counters and the written .npz must be identical.
"""

import argparse
import random
import shutil
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import legacy_convert_v2_1_2 as legacy  # noqa: E402

from wisecondorx import convert_tools  # noqa: E402
from wisecondorx.main import tool_convert  # noqa: E402

READ_LEN = 50
BINSIZES = [5e3, 1e3, 100.0]  # the CLI parses --binsize as a float

# contig, length. chr3 gets no reads; chrM and the decoy must be skipped.
CONTIGS = [
    ("chr1", 23_000),
    ("chr2", 12_000),
    ("chr3", 8_000),
    ("chrX", 11_000),
    ("chrY", 6_000),
    ("chrM", 1_000),
    ("chrUn_decoy", 3_000),
]

PAIRED, PROPER, UNMAPPED, MATE_UNMAPPED = 0x1, 0x2, 0x4, 0x8
REVERSE, MATE_REVERSE, READ1, READ2 = 0x10, 0x20, 0x40, 0x80
SECONDARY, QCFAIL, DUP, SUPPLEMENTARY = 0x100, 0x200, 0x400, 0x800
PP1 = PAIRED | PROPER | READ1 | MATE_REVERSE  # proper pair, first in pair
PP2 = PAIRED | PROPER | READ2 | REVERSE  # proper pair, second in pair


def explicit_reads():
    """Hand-written cases: (contig, pos, flag, mapq, mate_contig, mate_pos)."""
    r = []
    # bin edges: first base, last base of bin 0, first base of bin 1 (5 kb)
    r += [
        ("chr1", 0, PP1, 60, "chr1", 300),
        ("chr1", 4999, PP1, 60, "chr1", 5200),
    ]
    r += [("chr1", 5000, PP1, 60, "chr1", 5300)]
    # MAPQ 0 is dropped, MAPQ 1 is kept
    r += [
        ("chr1", 6000, PP1, 0, "chr1", 6300),
        ("chr1", 6010, PP1, 1, "chr1", 6310),
    ]
    # adjacent duplicates: same pos and mate pos -> second dropped
    r += [("chr1", 7000, PP1, 60, "chr1", 7300)] * 3
    # same pos, different mate pos -> both kept
    r += [
        ("chr1", 7100, PP1, 60, "chr1", 7400),
        ("chr1", 7100, PP1, 60, "chr1", 7450),
    ]
    # non-proper pairs: skipped, and must not update the duplicate state
    r += [("chr1", 8000, PP1, 60, "chr1", 8300)]
    r += [("chr1", 8000, PAIRED | READ1, 60, "chr2", 500)]
    r += [("chr1", 8000, PP1, 60, "chr1", 8300)]
    # unpaired reads: duplicate test on pos alone, larp2 left stale
    r += [
        ("chr1", 9000, 0, 60, None, -1),
        ("chr1", 9000, REVERSE, 60, None, -1),
    ]
    r += [("chr1", 9000, 0, 0, None, -1), ("chr1", 9050, 0, 60, None, -1)]
    # paired read right after an unpaired one at the same pos (stale larp2)
    r += [
        ("chr1", 9100, PP1, 60, "chr1", 9400),
        ("chr1", 9150, 0, 60, None, -1),
    ]
    r += [("chr1", 9150, PP1, 60, "chr1", 9400)]
    # flags the counting ignores: secondary, QC fail, duplicate, supplementary
    for i, f in enumerate([SECONDARY, QCFAIL, DUP, SUPPLEMENTARY]):
        r += [
            ("chr1", 10_000 + 100 * i, PP1 | f, 60, "chr1", 10_300 + 100 * i)
        ]
    # placed unmapped read (mate mapped)
    r += [("chr1", 11_000, PAIRED | UNMAPPED | READ2, 0, "chr1", 11_000)]
    # last base range of chr1 (last bin) and a read at the start of chr2
    r += [("chr1", 23_000 - READ_LEN, PP1, 60, "chr1", 22_700)]
    r += [("chr2", 0, PP1, 60, "chr2", 300)]
    # X and Y, plus reads on contigs that must be skipped
    r += [
        ("chrX", 100, PP1, 60, "chrX", 400),
        ("chrY", 5_000, 0, 60, None, -1),
    ]
    r += [
        ("chrM", 10, PP1, 60, "chrM", 300),
        ("chrUn_decoy", 10, 0, 60, None, -1),
    ]
    return r


def boundary_reads():
    """The duplicate state is carried across contigs (and across the empty
    chr3): the first read of a contig is dropped when it repeats the pos and
    mate pos of the previous contig's last read."""
    return [
        ("chr1", 1_000, PP1, 60, "chr1", 1_300),
        ("chr2", 100, PP1, 60, "chr2", 400),
        ("chr2", 5_000, PP1, 60, "chr2", 5_300),  # last read of chr2
        (
            "chrX",
            5_000,
            PP1,
            60,
            "chrX",
            5_300,
        ),  # dropped: same as chr2's last
        ("chrX", 5_000, PP1, 60, "chrX", 5_300),  # dropped: adjacent duplicate
        ("chrX", 5_500, 0, 60, None, -1),  # last read of chrX, unpaired
        ("chrY", 5_500, 0, 60, None, -1),  # dropped: same pos as chrX's last
        ("chrY", 5_600, 0, 60, None, -1),
    ]


def random_reads(n, seed):
    rng = random.Random(seed)
    lengths = dict(CONTIGS)
    flags = [
        PP1,
        PP2,
        PAIRED | READ1,
        0,
        REVERSE,
        PP1 | DUP,
        PP1 | SECONDARY,
        PP2 | SUPPLEMENTARY,
        PAIRED | READ2 | MATE_UNMAPPED,
    ]
    r = []
    for _ in range(n):
        c = rng.choice([c for c, _ in CONTIGS])
        # clustered positions so duplicates and same-pos reads happen often
        pos = rng.choice(range(0, lengths[c] - READ_LEN, 37))
        f = rng.choice(flags)
        mapq = rng.choice([0, 1, 20, 60, 60, 60])
        mpos = (
            -1 if not f & PAIRED else rng.choice([pos, pos + 200, pos + 300])
        )
        mpos = min(mpos, lengths[c] - READ_LEN)
        mate = c if f & PAIRED else None
        r.append((c, pos, f, mapq, mate, mpos))
        if rng.random() < 0.2:  # an exact duplicate right behind it
            r.append((c, pos, f, mapq, mate, mpos))
    return r


def write_fasta(path, names, seed=1):
    rng = random.Random(seed)
    seqs = {}
    with open(path, "w") as fh:
        for name, (_, length) in zip(names, CONTIGS):
            s = "".join(rng.choice("ACGT") for _ in range(length))
            seqs[name] = s
            fh.write(">{}\n".format(name))
            for i in range(0, length, 60):
                fh.write(s[i : i + 60] + "\n")
    pysam.faidx(str(path))
    return seqs


def write_alignments(tmp, reads, rename=None):
    """Write sorted, indexed BAM and CRAM; return (bam, cram, hidden_fasta)."""
    rename = rename or {}
    names = [rename.get(c, c) for c, _ in CONTIGS]
    fasta = tmp / "ref.fa"
    seqs = write_fasta(fasta, names)
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": n, "LN": ln} for n, (_, ln) in zip(names, CONTIGS)],
    }
    tid = {n: i for i, n in enumerate(names)}
    unsorted = tmp / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i, (c, pos, flag, mapq, mate, mpos) in enumerate(reads):
            c = rename.get(c, c)
            a = pysam.AlignedSegment(out.header)
            a.query_name = "r{}".format(i)
            a.flag = flag
            a.reference_id = tid[c]
            a.reference_start = pos
            a.mapping_quality = mapq
            a.query_sequence = seqs[c][pos : pos + READ_LEN]
            a.query_qualities = pysam.qualitystring_to_array("I" * READ_LEN)
            if not flag & UNMAPPED:
                a.cigarstring = "{}M".format(READ_LEN)
            if mate is not None:
                a.next_reference_id = tid[rename.get(mate, mate)]
                a.next_reference_start = mpos
            a.set_tag("NM", 0)
            out.write(a)
    bam = tmp / "reads.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    cram = tmp / "reads.cram"
    pysam.view(
        "-C", "-T", str(fasta), "-o", str(cram), str(bam), catch_stdout=False
    )
    pysam.index(str(cram))
    # Move the FASTA away from the path recorded in the CRAM header (UR:), so
    # only an explicit --reference can reach it.
    hidden = tmp / "hidden"
    hidden.mkdir()
    for f in (fasta, Path(str(fasta) + ".fai")):
        shutil.move(str(f), str(hidden / f.name))
    return bam, cram, hidden / "ref.fa"


def args_for(
    infile,
    binsize,
    reference=None,
    outfile=None,
    normdup=False,
    counter="python",
    cpus=1,
):
    """CLI arguments. The pysam loop by default: the C counter has its own
    tests (test_convert_c_counter.py), and must not be picked up from PATH."""
    return argparse.Namespace(
        infile=str(infile),
        outfile=str(outfile),
        reference=None if reference is None else str(reference),
        binsize=binsize,
        normdup=normdup,
        counter=counter,
        cpus=cpus,
    )


@pytest.fixture(autouse=True)
def no_reference_lookup(monkeypatch):
    """Block every way htslib could find a reference on its own (incl. EBI)."""
    monkeypatch.setenv("REF_PATH", "/nonexistent")
    monkeypatch.setenv("REF_CACHE", "/nonexistent")


DATASETS = {
    "explicit": lambda: explicit_reads(),
    "boundary": lambda: boundary_reads(),
    "random": lambda: explicit_reads() + random_reads(4000, seed=7),
}


@pytest.fixture(
    scope="module", params=sorted(DATASETS) + ["random_no_chr_prefix"]
)
def alignments(request, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(request.param)
    if request.param == "random_no_chr_prefix":
        rename = {c: c[3:] if c.startswith("chr") else c for c, _ in CONTIGS}
        return write_alignments(tmp, DATASETS["random"](), rename)
    return write_alignments(tmp, DATASETS[request.param]())


def assert_same(new, old):
    new_bins, new_qual = new
    old_bins, old_qual = old
    assert new_qual == old_qual
    assert new_bins.keys() == old_bins.keys()
    for k in old_bins:
        if old_bins[k] is None:
            assert new_bins[k] is None, k
        else:
            assert new_bins[k].dtype == old_bins[k].dtype, k
            np.testing.assert_array_equal(new_bins[k], old_bins[k], err_msg=k)


@pytest.mark.parametrize("binsize", BINSIZES)
@pytest.mark.parametrize("normdup", [False, True])
def test_cram_without_reference_matches_v2_1_2(alignments, binsize, normdup):
    _, cram, fasta = alignments
    old = legacy.convert_reads(
        args_for(cram, binsize, reference=fasta, normdup=normdup)
    )
    new = convert_tools.convert_reads(args_for(cram, binsize, normdup=normdup))
    assert_same(new, old)
    assert sum(int(v.sum()) for v in old[0].values() if v is not None) > 0


@pytest.mark.parametrize("binsize", BINSIZES)
def test_cram_with_reference_matches_v2_1_2(alignments, binsize):
    _, cram, fasta = alignments
    old = legacy.convert_reads(args_for(cram, binsize, reference=fasta))
    new = convert_tools.convert_reads(args_for(cram, binsize, reference=fasta))
    assert_same(new, old)


@pytest.mark.parametrize("binsize", BINSIZES)
def test_bam_matches_v2_1_2(alignments, binsize):
    bam, cram, fasta = alignments
    old = legacy.convert_reads(args_for(bam, binsize))
    new = convert_tools.convert_reads(args_for(bam, binsize))
    assert_same(new, old)
    # BAM and CRAM give the same counts. Not the same `mapped`/`unmapped`/
    # `no_coordinate`: those come from the index, and a .crai has no totals,
    # so they are 0 for CRAM input (in v2.1.2 too).
    index_stats = ("mapped", "unmapped", "no_coordinate")
    cram_bins, cram_qual = convert_tools.convert_reads(args_for(cram, binsize))
    assert all(cram_qual[k] == 0 for k in index_stats)

    def strip(q):
        return {k: v for k, v in q.items() if k not in index_stats}

    assert_same((cram_bins, strip(cram_qual)), (new[0], strip(new[1])))


def test_npz_file_identical(alignments, tmp_path):
    _, cram, fasta = alignments
    out_new = tmp_path / "new.npz"
    tool_convert(args_for(cram, 5e3, outfile=out_new))
    bins, qual = legacy.convert_reads(args_for(cram, 5e3, reference=fasta))
    out_old = tmp_path / "old.npz"
    np.savez_compressed(out_old, binsize=5e3, sample=bins, quality=qual)
    new, old = np.load(out_new, allow_pickle=True), np.load(
        out_old, allow_pickle=True
    )
    assert (
        sorted(new.files)
        == sorted(old.files)
        == ["binsize", "quality", "sample"]
    )
    assert new["binsize"].dtype == old["binsize"].dtype
    assert new["binsize"] == old["binsize"]
    assert_same(
        (new["sample"].item(), new["quality"].item()),
        (old["sample"].item(), old["quality"].item()),
    )


def test_legacy_needs_the_reference(alignments):
    """Sanity check of the harness: the FASTA really is out of reach."""
    _, cram, _ = alignments
    with pytest.raises(SystemExit):
        legacy.convert_reads(args_for(cram, 5e3))
    f = pysam.AlignmentFile(str(cram), "rc")
    with pytest.raises(Exception):
        for read in f.fetch("chr1" if "chr1" in f.references else "1"):
            read.query_sequence


def test_unsupported_extension_exits(tmp_path):
    with pytest.raises(SystemExit):
        convert_tools.convert_reads(args_for(tmp_path / "reads.sam", 5e3))


def test_explicit_cases_are_exercised(tmp_path):
    """The hand-written cases must actually trigger each filter."""
    bam, _, _ = write_alignments(tmp_path, explicit_reads())
    _, q = convert_tools.convert_reads(args_for(bam, 5e3))
    assert (
        q["filter_rmdup"] > 0 and q["filter_mapq"] > 0 and q["pair_fail"] > 0
    )
