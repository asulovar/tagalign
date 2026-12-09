# Multi-stage reproducible build for tagalign (CPU-first Rust pangenome long-read aligner)
FROM rust:1.86-slim-bookworm AS builder

WORKDIR /build
COPY Cargo.toml Cargo.lock* ./
COPY src ./src
COPY tests ./tests
COPY testdata ./testdata

RUN cargo build --release --locked 2>/dev/null || cargo build --release

FROM debian:bookworm-slim AS runtime

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates gzip \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/target/release/tagalign /usr/local/bin/tagalign

LABEL org.opencontainers.image.title="tagalign" \
      org.opencontainers.image.description="Graphless compressed pangenome long-read aligner (PacBio HiFi & ONT R10.4.1)" \
      org.opencontainers.image.licenses="MIT"

ENTRYPOINT ["tagalign"]
CMD ["--help"]
