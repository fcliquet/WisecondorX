FROM continuumio/miniconda3:latest

LABEL maintainer="fcliquet"
LABEL org.opencontainers.image.source="https://github.com/fcliquet/WisecondorX"

# Install R + Bioconductor packages + faiss via conda
RUN conda install -y -c conda-forge -c bioconda \
        python=3.12 \
        r-base \
        r-jsonlite \
        bioconductor-dnacopy \
        pysam \
        faiss-cpu \
        htslib \
    && conda clean -a -y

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

# The convert tests: the pysam loop and this image's wcx-count against the
# v2.1.2 code, on synthetic BAM and CRAM files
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
