# WisecondorX

## Project Overview

WisecondorX is a shallow WGS copy number variant detection tool.

## Development

- Package manager: **uv** — always use `uv run` for Python, `uv add` for deps
- Python: 3.12 (requires `>=3.9,<3.14` — scikit-learn<=1.4.2 fails on 3.14)
- Build: hatchling (`pyproject.toml`)
- Install with ANN backends: `uv sync --extra fast --extra ann`
- CPU-only: faiss-cpu, no CUDA. Dev on M4 Mac, production on Linux AMD.

## Key Source Files

- `src/wisecondorx/newref_tools.py` — masking, PCA, KNN backends, null ratios
- `src/wisecondorx/newref_control.py` — newref orchestration (prep, main, merge)
- `src/wisecondorx/main.py` — CLI entry point
- `src/wisecondorx/predict_tools.py` — prediction (uses reference indexes/distances)
- `src/wisecondorx/overall_tools.py` — sample loading, bin scaling

## Architecture: newref pipeline

1. Load samples → gender model → masking
2. `tool_newref_prep`: normalize → early masking → PCA correction → PCA distance filter → dim reduction
3. `tool_newref_main`: faiss/hnswlib/sklearn KNN → joblib-parallel null ratios → save
4. Repeat for A(utosomal), F(emale gonosomal), M(ale gonosomal)
5. `tool_newref_merge`: combine into final .npz

## Critical Constraints

- `indexes` in .npz are indices into chr_data (all bins excluding current chromosome)
  — predict_tools.py:_normalize_once() depends on this exact format
- Distances are squared L2 (native faiss/hnswlib format)
- Output .npz structure must match: same keys, dtypes for predict compatibility
- KNN backend chain: faiss-cpu → hnswlib → sklearn (auto-detected at import)
- `convert` counting rules are frozen: `tests/legacy_convert_v2_1_2.py` is the oracle and
  the equality tests must stay green (quirks included: own adjacent-read dedup, no
  secondary/supplementary filter, duplicate state carried across contigs)
- `convert` opens CRAMs with `required_fields` (FLAG, RNAME, POS, MAPQ, RNEXT, PNEXT);
  reading seq/qual/tags there would make the reference FASTA mandatory again
- `predict`'s normalisation and z-scoring are frozen too: `tests/legacy_predict_v2_3_1.py`
  is the oracle and `tests/test_predict_equality.py` requires bit-identical results
  (summation order included: `get_z_score` sums sequentially when 2.3.1 summed Python
  objects, see `main._null_ratios_per_bin`)
- `predict --resegment`/`--resegment-all` run CBS on all segments in ONE `Rscript`
  (`include/CBS.R` with a `segments` list; it resets the seed before each one).
  `tests/legacy_resegment_v2_4_0.py` + `tests/legacy_CBS_v2_4_0.R` (one run per segment)
  are the oracle; `tests/test_resegment_equality.py` needs Rscript + DNAcopy. Keep each
  segment's DNAcopy input (chr 1 of a 23-chr "F" input, `[0]` padding) unchanged
- `convert` has two read counters that must stay identical: the pysam loop
  (`count_with_pysam`) and `csrc/wcx_count.c` (`wcx-count`, used when on PATH; Python
  still picks the contigs and writes the .npz). Change one, change both, and run
  `tests/test_convert_c_counter.py` (needs htslib: `HTSLIB_PREFIX=/opt/homebrew` on the Mac)

## Gotchas

- After depth normalization, per-bin values are ~1/n_bins (e.g. 3e-5 for 30k bins)
  — never use absolute thresholds; use relative (fraction of median)
- With few samples (e.g. 10), PCA n_components is capped at n_samples-1
- Early masking can remove too many bins if thresholds are absolute
- **Autosomal/gender mask mismatch (fixed):** The autosomal reference (`mask`,
  `indexes`, `distances`) is built from all samples, while gender-specific
  references (`mask.M`/`mask.F`) are built from only male/female samples.
  Their autosomal portions can differ (different bins pass the CV filter in
  each cohort). Before the fix, autosomal results were concatenated with
  gonosomal results and inflated using the gender mask, causing a positional
  shift. At 1kb bins with males this was a 236-bin offset that silently
  corrupted CNV signals. Fixed by remapping autosomal results to the gender
  mask's autosomal space before concatenation (`_remap_autosomal_to_gender_mask`
  in `main.py`).

## Testing

```bash
# Unit tests (convert equality harness incl. the C counter, ~4 s)
HTSLIB_PREFIX=/opt/homebrew uv run --extra testing pytest tests
# Build the C counter (put csrc/ on PATH, or `make install PREFIX=...`)
make -C csrc HTSLIB=/opt/homebrew
# Build reference with example data (10 samples, 5k binsize)
uv run wisecondorx newref examples/npz_files/*.npz /tmp/ref_test.npz --cpus 4
# At native 5k binsize (~550k bins):
uv run wisecondorx newref examples/npz_files/*.npz /tmp/ref_5k.npz --cpus 4 --binsize 5000
```
