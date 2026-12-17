# hash:sha256:fabcb46e9f1c67b84a0d61cfe511878d01f0e9963c9a2127c8219d3d4f930255
ARG REGISTRY_HOST
FROM $REGISTRY_HOST/codeocean/code-server-python-extensions-pack:code-server4.101.2python3.12.4aind-metadata-mcp0.4.2

ARG DEBIAN_FRONTEND=noninteractive
ARG GIT_ASKPASS
COPY git-ask-pass /

RUN mamba install -y --channel=bioconda \
        seqkit==2.10.1 \
        snakemake==9.27.2 \
    && mamba clean -ya

RUN pip install -U --no-cache-dir \
    altair==5.5.0 \
    biopython==1.85 \
    dask==2025.10.0 \
    distributed==2025.10.0 \
    ipykernel==7.4.0 \
    nbclient==0.11.0 \
    nbconvert==7.18.0 \
    pandas==2.3.3 \
    pyarrow==22.0.0 \
    python-levenshtein==0.27.1 \
    regex==2025.9.18 \
    vl-convert-python==1.9.0.post1
