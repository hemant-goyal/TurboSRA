FROM python:3.12-slim

LABEL org.opencontainers.image.title="TurboSRA" \
      org.opencontainers.image.description="Fast, integrity-verified multi-database bioinformatics downloader" \
      org.opencontainers.image.source="https://github.com/hemant-goyal/TurboSRA"

RUN apt-get update \
    && apt-get install -y --no-install-recommends aria2 pigz curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src

RUN pip install --no-cache-dir .

ENTRYPOINT ["turbosra"]
CMD ["--help"]
