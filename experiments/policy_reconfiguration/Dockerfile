FROM python:3.12-slim-bookworm@sha256:44cf1793efa7c7a476bb0f2cff81443f4a072c90c1cb127e2924933daa3e8c64
RUN sed -i 's|http://deb.debian.org|https://deb.debian.org|g' /etc/apt/sources.list.d/debian.sources \
    && apt-get update \
    && apt-get install -y --no-install-recommends libsodium23 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /artifact
ENV PYTHONPATH=/artifact:/artifact/research PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
COPY . /artifact
USER 65532:65532
