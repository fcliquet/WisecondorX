/*
 * wcx-count: the read-counting loop of `wisecondorx convert`, in C on htslib.
 *
 * It must give exactly what convert_tools.convert_reads gives with pysam
 * (tests/test_convert_c_counter.py checks it against the v2.1.2 code):
 *   - contigs are counted in the order given on the command line, and the
 *     duplicate state (pos and mate pos of the previous read) is carried from
 *     one contig to the next;
 *   - paired reads: skipped if not a proper pair; a duplicate if pos and mate
 *     pos equal the previous read's; otherwise counted in bin pos / binsize
 *     when MAPQ >= 1;
 *   - unpaired reads: the same, with pos alone for the duplicate test, and the
 *     previous mate pos is left as it was;
 *   - no other flag is looked at (0x400, secondary, supplementary, QC fail).
 *
 * CRAMs are decoded with only FLAG, RNAME, POS, MAPQ, RNEXT and PNEXT, so no
 * reference FASTA is needed. Which contigs to count, and the .npz, are left
 * to Python.
 *
 * Usage: wcx-count [-d] [-@ THREADS] [-T REF] [--] INFILE BINSIZE OUTFILE CONTIG...
 * (put "--" before INFILE when an argument may start with "-": GNU getopt
 * reorders arguments)
 * Writes the int32 bin counts of each contig, one after the other, to OUTFILE
 * (native byte order), and to stdout one line per contig
 * ("contig<TAB>name<TAB>n_bins") then one line of filter counters
 * ("counters<TAB>seen<TAB>mapq<TAB>rmdup<TAB>pair_fail").
 */

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <htslib/hts.h>
#include <htslib/sam.h>

#define WCX_COUNT_VERSION "1"

static void usage(FILE *fp)
{
    fprintf(fp,
            "Usage: wcx-count [-d] [-@ THREADS] [-T REF] [--] INFILE BINSIZE "
            "OUTFILE CONTIG...\n"
            "  -d          keep duplicates (wisecondorx convert --normdup)\n"
            "  -@ THREADS  decompression threads (default 1)\n"
            "  -T REF      reference FASTA (never needed: only the counting "
            "fields are decoded)\n"
            "  -V          print the version and exit\n");
}

static int fail(const char *msg, const char *arg)
{
    fprintf(stderr, "wcx-count: %s%s%s\n", msg, arg ? ": " : "",
            arg ? arg : "");
    return 1;
}

int main(int argc, char **argv)
{
    int normdup = 0, threads = 1, c;
    const char *ref = NULL;
    while ((c = getopt(argc, argv, "d@:T:Vh")) >= 0) {
        switch (c) {
        case 'd': normdup = 1; break;
        case '@': threads = atoi(optarg); break;
        case 'T': ref = optarg; break;
        case 'V':
            printf("wcx-count %s (htslib %s)\n", WCX_COUNT_VERSION,
                   hts_version());
            return 0;
        case 'h': usage(stdout); return 0;
        default: usage(stderr); return 2;
        }
    }
    if (argc - optind < 4) {
        usage(stderr);
        return 2;
    }
    const char *fn = argv[optind];
    char *end;
    errno = 0;
    double binsize = strtod(argv[optind + 1], &end);
    if (errno || *end || !(binsize > 0))
        return fail("invalid bin size", argv[optind + 1]);
    const char *outfn = argv[optind + 2];

    samFile *in = sam_open(fn, "r");
    if (!in) return fail("cannot open", fn);
    if (hts_get_format(in)->format == cram) {
        hts_set_opt(in, CRAM_OPT_REQUIRED_FIELDS,
                    SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_RNEXT |
                        SAM_PNEXT);
        hts_set_opt(in, CRAM_OPT_DECODE_MD, 0);
        if (ref && hts_set_fai_filename(in, ref) != 0)
            return fail("cannot use reference", ref);
    }
    if (threads > 1 && hts_set_threads(in, threads) != 0)
        return fail("cannot start threads", NULL);
    sam_hdr_t *h = sam_hdr_read(in);
    if (!h) return fail("cannot read header", fn);
    hts_idx_t *idx = sam_index_load(in, fn);
    if (!idx) return fail("cannot load index (.bai/.crai)", fn);
    FILE *out = fopen(outfn, "wb");
    if (!out) return fail("cannot write", outfn);

    bam1_t *b = bam_init1();
    int64_t seen = 0, mapq = 0, rmdup = 0, pairf = 0;
    hts_pos_t larp = -1, larp2 = -1;

    for (int i = optind + 3; i < argc; i++) {
        const char *name = argv[i];
        int tid = sam_hdr_name2tid(h, name);
        if (tid < 0) return fail("contig not in header", name);
        hts_pos_t len = sam_hdr_tid2len(h, tid);
        /* Python: int(length / float(binsize) + 1) */
        int64_t nb = (int64_t)((double)len / binsize + 1);
        int32_t *cnt = calloc(nb, sizeof *cnt);
        if (!cnt) return fail("out of memory", name);
        hts_itr_t *it = sam_itr_queryi(idx, tid, 0, HTS_POS_MAX);
        if (!it) return fail("cannot query", name);
        int r;
        while ((r = sam_itr_next(in, it, b)) >= 0) {
            uint16_t f = b->core.flag;
            hts_pos_t pos = b->core.pos;
            int dup;
            if (f & BAM_FPAIRED) {
                if (!(f & BAM_FPROPER_PAIR)) {
                    pairf++;
                    continue;
                }
                dup = !normdup && larp == pos && larp2 == b->core.mpos;
                larp2 = b->core.mpos;
            } else {
                dup = !normdup && larp == pos;
            }
            if (dup) {
                rmdup++;
            } else if (b->core.qual >= 1) {
                /* Python: int(pos / binsize), float division */
                int64_t bin = (int64_t)((double)pos / binsize);
                if (pos < 0 || bin >= nb) {
                    char msg[256];
                    snprintf(msg, sizeof msg, "%s:%" PRId64, name,
                             (int64_t)pos + 1);
                    return fail("read outside its contig", msg);
                }
                cnt[bin]++;
            } else {
                mapq++;
            }
            seen++;
            larp = pos;
        }
        if (r < -1) return fail("error while reading", name);
        hts_itr_destroy(it);
        if (fwrite(cnt, sizeof *cnt, nb, out) != (size_t)nb)
            return fail("cannot write", outfn);
        free(cnt);
        printf("contig\t%s\t%" PRId64 "\n", name, nb);
    }
    if (fclose(out) != 0) return fail("cannot write", outfn);
    printf("counters\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\n",
           seen, mapq, rmdup, pairf);

    bam_destroy1(b);
    hts_idx_destroy(idx);
    sam_hdr_destroy(h);
    if (sam_close(in) < 0) return fail("error closing", fn);
    return 0;
}
