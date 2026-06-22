# VarNova reproducibility image — builds the CLI from source and bundles the
# accuracy/benchmark scripts. ANNOVAR and VEP are NOT bundled (ANNOVAR requires
# a registration-gated license download; VEP needs large genome caches) — see
# REPRODUCIBILITY.md for how to mount your own installations for comparison.

FROM rust:1.79-slim AS builder

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY crates/varnova-core ./crates/varnova-core
COPY crates/varnova-io ./crates/varnova-io
COPY crates/varnova-anno ./crates/varnova-anno
COPY crates/varnova-cli ./crates/varnova-cli

# varnova-py (Python bindings) is intentionally excluded from this image —
# it pins pyo3 0.21, which caps supported Python at 3.12; building it here
# would tie the image to a specific host Python version for no benefit to
# the CLI-based benchmark/accuracy workflow this image exists to reproduce.
RUN cargo build --release -p varnova-core -p varnova-io -p varnova-anno -p varnova

FROM debian:bookworm-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-pip perl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /varnova
COPY --from=builder /build/target/release/varnova /usr/local/bin/varnova
COPY benchmark ./benchmark
COPY testVCF ./testVCF
COPY README.md REPRODUCIBILITY.md ./

ENTRYPOINT ["varnova"]
CMD ["--help"]
