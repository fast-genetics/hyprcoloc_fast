# hyprcoloc_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t hyprcoloc_fast .
#   docker run --rm -v "$PWD":/data hyprcoloc_fast run --betas /data/betas.tsv --ses /data/ses.tsv --out /data/out
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has bundled cases compiled in
COPY tests/golden ./tests/golden
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/hyprcoloc_fast /usr/local/bin/hyprcoloc_fast
ENTRYPOINT ["hyprcoloc_fast"]
