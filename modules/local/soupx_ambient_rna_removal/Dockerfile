# Multi-architecture Dockerfile for SoupX
# The micromamba base image automatically supports multiple architectures
# When building with buildx, conda/mamba will install architecture-specific binaries
FROM mambaorg/micromamba:latest

LABEL maintainer="scrnaseqflow"
LABEL description="Docker image for SoupX ambient RNA removal"
LABEL software="r-soupx"

# Set environment variables
ENV PYTHONUNBUFFERED=1

# Set working directory
WORKDIR /workspace

USER root

# Install packages using micromamba
# IMPORTANT: When building with buildx for multiple platforms:
# - Conda/mamba automatically downloads architecture-specific pre-compiled binaries
# - For linux/amd64: downloads x86_64 binaries
# - For linux/arm64: downloads aarch64 binaries
# This ensures binaries are compatible with the target architecture
RUN micromamba install -y -n base -c conda-forge -c bioconda \
    r-base=4.5 \
    r-soupx=1.6.2 && \
    micromamba clean --all --yes

# Install procps for nextflow to collect task metrics
RUN apt-get update && apt-get install -y procps && \
    rm -rf /var/lib/apt/lists/*

# Switch back to micromamba user
USER $MAMBA_USER

CMD ["/bin/bash"]

