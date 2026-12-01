FROM continuumio/miniconda3:latest

LABEL maintainer="fcliquet"
LABEL org.opencontainers.image.source="https://github.com/fcliquet/WisecondorX"

ARG TARGETARCH

# Install R + Bioconductor packages + faiss via conda.
# On amd64, conda-forge picks builds (faiss among them) for the CPU of the
# machine running the build: on an AVX-512 GitHub runner it chose level 4, and
# the 2.3.0 image died with "Illegal instruction" on Maestro. Tell conda the
# CPU is x86-64-v3 (AVX2), whatever builds the image, and pin level 3, which
# 2.2.0 and 2.2.1 ran with there.
RUN if [ "$TARGETARCH" = "amd64" ]; then \
        export CONDA_OVERRIDE_ARCHSPEC=x86_64_v3; \
        MICROARCH="_x86_64-microarch-level=3"; fi \
    && conda install -y -c conda-forge -c bioconda \
        python=3.12 \
        r-base \
        r-jsonlite \
        bioconductor-dnacopy \
        pysam \
        faiss-cpu \
        htslib \
        $MICROARCH \
    && conda clean -a -y \
    && if [ "$TARGETARCH" = "amd64" ]; then \
        ls /opt/conda/conda-meta | grep -q '^_x86_64-microarch-level-3-' \
        || { echo "conda did not install microarch level 3" >&2; exit 1; }; fi

COPY . /app
WORKDIR /app

# wcx-count: the C read counter `convert` uses when it is on PATH, built
# against conda's htslib (the compiler is removed afterwards)
RUN apt-get update \
    && apt-get install -y --no-install-recommends gcc libc6-dev make \
    && make -C csrc install HTSLIB=/opt/conda PREFIX=/opt/conda \
    && apt-get purge -y --auto-remove gcc libc6-dev make \
    && rm -rf /var/lib/apt/lists/* csrc/wcx-count

# Install WisecondorX via pip
RUN pip install --no-cache-dir .

# The equality tests: convert (the pysam loop and this image's wcx-count
# against the v2.1.2 code, on synthetic BAM and CRAM files) and predict's
# normalisation and z-scores (against the v2.3.1 code, bit for bit, with this
# image's numpy), and the one-Rscript resegmentation (against v2.4.0's one run
# per segment, with this image's R and DNAcopy)
RUN pip install --no-cache-dir pytest \
    && WCX_COUNT=/opt/conda/bin/wcx-count \
        python -m pytest -q -p no:cacheprovider tests \
    && pip uninstall -y pytest

# Smoke test: verify key tools are available
RUN wisecondorx --help \
    && python -c "import wisecondorx; print('WisecondorX installed')" \
    && python -c "import faiss; print(f'faiss {faiss.__version__}')" \
    && python -c "import pysam; print(f'pysam {pysam.__version__}')" \
    && wcx-count -V \
    && Rscript -e "library(DNAcopy); cat('DNAcopy OK\n')" \
    && Rscript -e "library(jsonlite); cat('jsonlite OK\n')"

WORKDIR /data
ENTRYPOINT ["wisecondorx"]
