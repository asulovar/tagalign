# Multi-stage reproducible build for tagalign (CPU-first Rust pangenome long-read aligner)
FROM rust:1.91-slim-bookworm AS builder

WORKDIR /build
COPY Cargo.toml Cargo.lock* build.rs ./
COPY src ./src
COPY models ./models
COPY tests ./tests
COPY testdata ./testdata

RUN cargo build --release --locked

FROM debian:bookworm-slim AS runtime

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates gzip \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/target/release/tagalign /usr/local/bin/tagalign

LABEL org.opencontainers.image.title="tagalign" \
      org.opencontainers.image.description="Long reads to variants on a human pangenome (PacBio HiFi and Oxford Nanopore)" \
      org.opencontainers.image.licenses="PolyForm-Noncommercial-1.0.0"

ENTRYPOINT ["tagalign"]
CMD ["--help"]
