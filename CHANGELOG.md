# Changelog

## 2.4.1

### Changed
- **`--resegment` / `--resegment-all` run CBS on every segment in one `Rscript`, with
  identical output.** 2.4.0 started `Rscript include/CBS.R` once per segment (~0.4 s each
  on Maestro, so ~9 of the ~13 min of a 1 kb sample with 1,469 segments). `CBS.R` now
  also takes a `segments` list: each segment goes through the same code as before, as
  chromosome 1 of the same 23-chromosome input, and `set.seed(seed)` is called before
  each one, so with `--seed` the nested segments are the ones 2.4.0 found. Without
  `--seed` each 2.4.0 run had its own random state, so exact identity is impossible
  there; the batched run continues one random stream.
- On the M4 with `--zscore 5 --minrefbins 50 --resegment-all --fix-zero-bins --seed 1
  --bed` (reference from the ten example 5 kb `.npz`, `--refsize 100`): every output
  file of C0011DK, C0011F0 and C0011F1 is byte-identical to 2.4.0's; also with
  `--zscore 3 --resegment-alpha 0.01`, `--zscore 2 --resegment-alpha 0.05` and
  `--beta 0.5 --resegment`. The resegment step of C0011DK (73 segments) takes 3 s instead
  of 14 s, the whole `predict` 14 s instead of 25 s. (None of these real samples has a
  nested event; the tests below cover those.)
- `predict_tools._run_cbs_on_segment` is replaced by `_run_cbs_on_segments` (a list of
  segments in, a list of sub-segment lists out); the main CBS pass is unchanged.

### Added
- `tests/test_resegment_equality.py` against `tests/legacy_resegment_v2_4_0.py` and
  `tests/legacy_CBS_v2_4_0.R` (2.4.0's one run per segment, frozen): the batched CBS
  output per segment, and `resegment_all_segments` / `resegment_aberrations` on synthetic
  segment tables (embedded gains and losses, blacklisted bins, NaN gaps longer than
  `--gap-size`, segments too short or too empty to resegment, z-score and beta mode,
  `--resegment-alpha`), compared exactly with seeds; the main pass of the new `CBS.R`
  against 2.4.0's (male and female). Skipped without `Rscript`, DNAcopy and jsonlite;
  the Docker build runs them.

## 2.4.0

### Changed
- **`predict` is 6–8× faster at 1 kb, with identical output.** Profiling showed that most
  of its time went to per-value Python loops written for 100 kb bins: `get_z_score` walked
  every null ratio of every bin (about 250 M values per pass, twice: once for the CBS
  segments, once for the per-chromosome z-scores of `_statistics.txt`), and
  `_normalize_once` ran one Python iteration per bin, three times. Both are now vectorised:
  - the null ratios stay a float matrix (bins × null samples, NaN where there is no
    information) instead of becoming per-bin Python lists (`main._null_ratios_per_bin`
    replaces `_remap_null_ratios`); `get_z_score` reduces each segment with array
    operations;
  - `_normalize_once` works on chunks of 50,000 bins, grouped by the number of reference
    values, so mean, standard deviation and median are computed on the same values in the
    same order as before;
  - `normalize` reads `indexes` and `distances` once per pass instead of 8 times (the
    reference is a compressed `.npz`, decompressed on every access), and the gonosomal pass
    reuses the autosomal reference-distance cutoff, which 2.3.1 recomputed from the same
    array;
  - the null ratios are read from the reference after both normalisations.
- Results are bit-identical, including summation order: where 2.3.1 happened to sum the
  null ratios as Python objects (both references with as many null samples and no bin
  missing from the autosomal mask), `get_z_score` sums sequentially too. On the M4 with
  `--zscore 5 --minrefbins 50 --resegment-all --fix-zero-bins --seed 1`, every output file
  (`_bins.bed`, `_segments.bed`, `_aberrations.bed`, `_statistics.txt`, `_regions.bed`) is
  byte-identical to 2.3.1's:
  - synthetic 1 kb reference (90 controls, `--refsize 100`, 2.9 M bins), male sample:
    652 s → 77 s, peak RSS 16.4 → 10.6 GB; female sample: 786 s → 131 s, 15.0 → 8.9 GB
    (95 s of which is `--resegment-all`'s one `Rscript` per segment: 371 segments on this
    synthetic sample, ~75 on real ones);
  - real 5 kb samples (reference from the ten example `.npz`): 62 s → 23 s; also
    identical with `--beta 1 --resegment --blacklist --regions` and with the default flags.
- `get_weights`, `get_optimal_cutoff`, `normalize_repeat` and `_normalize_once` take arrays
  instead of the reference `NpzFile`; `predict_control.normalize` takes and returns the
  cutoff. `pandas` is no longer used by `overall_tools`.

### Added
- `tests/test_predict_equality.py` against `tests/legacy_predict_v2_3_1.py` (the 2.3.1
  code, frozen): normalisation (autosomal and both gonosomal passes, chunk boundaries,
  empty reference sets, NaN/inf sample values), weights and cutoff, the null-ratio
  assembly (identical, flipped and shrunk masks; null references 1 to 12 wide) and the
  z-scores (empty, single-bin, all-zero and whole-chromosome segments, the ±1000 clamp,
  `"nan"`), all compared bit for bit. Deliberate breaks (pairwise instead of sequential
  sums and the reverse, strided sums, `> 0` for `>= 0`, the gonosomal cutoff from the
  gonosomal distances, a median that skips zeros) all fail them. The Docker build runs
  them.

## 2.3.1

### Fixed
- **The amd64 Docker image crashed with "Illegal instruction" on CPUs without AVX-512.**
  conda-forge ships faiss (and others) per x86-64 level and picks the level of the machine
  that builds the image. 2.3.0 was built on an AVX-512 GitHub runner, got level 4, and every
  `wisecondorx` command died at startup (exit 132) on Maestro, where 2.2.x (level 3) ran.
  The Dockerfile now sets `CONDA_OVERRIDE_ARCHSPEC=x86_64_v3` and pins
  `_x86_64-microarch-level=3` on amd64, so the image is the same whatever builds it, and the
  build fails if another level is installed. No code change: counts and outputs are those of
  2.3.0.

## 2.3.0

### Added
- **`wcx-count`, a C read counter for `convert`** (`csrc/wcx_count.c`, ~150 lines on
  htslib). It runs the same counting loop as the pysam code, so the counts are identical,
  without a Python object per read. `convert` uses it when it is on `PATH` (`--counter auto`,
  the default) and falls back to the pysam loop otherwise; `--counter c` / `--counter python`
  force one. `--cpus` sets its decompression threads. Python still chooses the contigs and
  writes the `.npz`, so the format can't drift. If `wcx-count` fails, `convert` stops: there
  is no silent fallback.
- On C0XYKYX (995 M records, no FASTA, M4, the whole CLI at 1 kb): 79 s on 1 thread,
  19 s on 4, against 438 s for the pysam loop. The output is identical in all 3,088,281 bins
  and every filter counter.
- The Docker image builds `wcx-count` against conda's htslib and runs the convert tests at
  build time.
- `tests/test_convert_c_counter.py`: the C counter against the 2.1.2 code on the same
  synthetic BAM/CRAM files (bin sizes 5000/1000/100, `--normdup`, 1 and 4 threads, with
  and without the reference), plus fallback and error handling. Deliberate breaks of the C
  code (MAPQ ≥ 2, resetting the duplicate state per contig, an unpaired read resetting the
  mate position, a non-proper pair updating the duplicate state, ignoring `--normdup`,
  dropping PNEXT from the decoded fields) all fail it.

### Changed
- `convert_tools.convert_reads` split into `selected_contigs`, `count_with_pysam` and
  `count_with_wcx_count`; the pysam loop itself is unchanged.

## 2.2.1

### Fixed
- **`quality["post_retro"]` overflow in `convert`.** The reads-kept total was accumulated
  with Python's `sum` over `int32` bin arrays, which under numpy 2 stays `np.int32` and
  wraps (with only a RuntimeWarning) above 2,147,483,647 kept reads, about 3x the 738 M
  kept from a typical GHFC WGS CRAM.
  It is now summed in `int64` and stored as a Python `int`. Only this QC counter changes
  type (older numpy already gave `int64`); the bin counts are unchanged.

### Added
- `tests/test_convert_quality.py`: drives the total past 4e9 by pre-filling the bins,
  checks the exact value, and shows that the 2.1.2 code wraps on the same input.

## 2.2.0

### Changed
- **`convert` decodes only the CRAM fields it needs** (FLAG, RNAME, POS, MAPQ, RNEXT,
  PNEXT, via htslib `required_fields`). Sequences, qualities and tags are no longer
  decompressed or reconstructed, so CRAM input no longer needs `--reference`; when given,
  it is still passed on. Counts and `.npz` contents are identical to 2.1.2.

### Added
- `tests/`: equality harness for `convert` against a verbatim copy of the 2.1.2 code
  (BAM and CRAM, with and without the reference, bin sizes 5000/1000/100, `--normdup`,
  hand-written edge cases plus 4,000 random reads, `chr`-prefixed and bare contig names).
  Deliberate breaks (MAPQ ≥ 2, resetting the duplicate state per contig, dropping PNEXT
  from the decoded fields) all fail it.
- `pytest` in the `testing` extra.

### Performance
- Whole-genome WGS CRAM (995 M reads, 12 GB), Apple M4: the read loop takes 474 s
  without the reference; decoding of the unused fields is gone.

## 2.1.0 – 2.1.2

- Fix autosomal/gender mask mismatch in predict normalisation (positional shift of
  autosomal bins in male samples when the masks differ).
- `--resegment-all`, `--gap-size`, `--resegment-alpha`; `--fix-zero-bins` and `--resegment`
  for germline CNV detection.
- Docker image published to Docker Hub on every release (2.1.1); miniconda3-based build (2.1.2).

## 2.0.0

Major performance and architecture overhaul for reference building (`newref`).

### Added
- **Approximate Nearest Neighbor search** using faiss-cpu (`IndexFlatL2` / `IndexIVFFlat`),
  with tiered fallback to hnswlib then sklearn `NearestNeighbors`
- **PCA dimensionality reduction** before KNN — reduces bin representations from n_samples
  to configurable number of components (default: 30) for faster distance computation
- **Early bin masking** — pre-filters bins with near-zero mean (<1% of median) or excessive
  coefficient of variation (>3x median CV) before PCA and KNN
- **Chunked processing** — processes bins in configurable chunks (default: 50,000) to bound
  peak RAM regardless of total bin count
- **Joblib parallelism** for null ratio computation over bin chunks
- **Vectorized null ratio computation** — replaces Python loops with numpy operations
- New CLI arguments: `--chunk-size`, `--n-components`, `--pcacomp`
- Reference QC (`qc_reference`) now runs automatically after `newref`
- Gonosomal references (F/M) now respect `--cpus` (previously hardcoded to 1)

### Changed
- **Project management migrated to uv** with `pyproject.toml` (hatchling build system)
- Removed `setup.cfg` and `setup.py`
- Python requirement updated to `>=3.9,<3.14`
- `faiss-cpu` and `hnswlib` are optional dependencies (`--extra fast`, `--extra ann`)
- `joblib` added as explicit dependency (was transitive via scikit-learn)
- KNN distances are now squared L2 in reduced PCA space (prediction uses adaptive cutoff,
  so this is transparent)

### Removed
- Exact KNN implementation (`get_ref_for_bins`, `get_reference`) — replaced by ANN backends
- Thread-based parallelism via `ThreadPoolExecutor` — replaced by joblib
- Intermediate part-file mechanism (`_tool_newref_part`, `tool_newref_post`) — no longer needed
  since ANN search is fast enough for direct processing

### Performance
- Reference building at 100kb binsize (~27k bins): ~15s vs ~60s (4x faster)
- Reference building at 5kb binsize (~550k bins): ~4.5min vs hours
- Enables reference building at 1kb binsize (~3M bins) which was previously intractable

## 1.2.10

- Added reference QC module
- PCA distance filtering for anomalous bin removal
- Docker and Conda configuration files
- Custom regions bed file output

## 1.2.9 and earlier

See git history for previous changes.
