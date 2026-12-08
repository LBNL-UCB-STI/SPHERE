FROM python:3.11-slim
ARG IMAGE_VERSION=dev
ARG PACKAGE_VERSION=0.0.0
LABEL org.opencontainers.image.source="https://github.com/LBNL-UCB-STI/SPHERE"
LABEL org.opencontainers.image.title="sphere"
LABEL org.opencontainers.image.description="SPHERE health impact assessment container"
LABEL org.opencontainers.image.version="$IMAGE_VERSION"

WORKDIR /work
COPY pyproject.toml README.md ./
COPY src src
RUN SETUPTOOLS_SCM_PRETEND_VERSION="$PACKAGE_VERSION" pip install --no-cache-dir .

ENV PYTHONUNBUFFERED=1
WORKDIR /app
RUN mkdir -p /app/workspace
