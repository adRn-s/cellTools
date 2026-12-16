# cellStudio image (podman or docker):  podman build --build-context umapx=../umapx -t cellstudio .
#   targets: runtime (default), dev (editable install, for compose's `dev` service)
#   build context `umapx`: a checkout of the umapx crate (private repo, so it is passed in, not cloned)

# ---- 1. Rust release binaries -------------------------------------------------------------
FROM docker.io/library/rust:1-bookworm AS rust
RUN apt-get update \
 && apt-get install -y --no-install-recommends cmake zlib1g-dev libbz2-dev liblzma-dev libclang-dev \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /build/rust
# dependency layer: only manifests, with stub sources, so source edits do not refetch/rebuild crates
COPY rust/Cargo.toml rust/Cargo.lock ./
RUN mkdir src \
 && echo "" > src/lib.rs \
 && for p in $(sed -n 's/^path = "\(src\/.*\.rs\)"/\1/p' Cargo.toml | sort -u | grep -v '^src/lib.rs$'); do \
        echo "fn main() {}" > "$p"; done \
 && cargo build --release --locked 2>&1 | tail -n 5 \
 && rm -rf src
COPY rust/src ./src
COPY rust/testdata ./testdata
RUN find src -name '*.rs' -exec touch {} + \
 && cargo build --release --locked \
 && mkdir /out \
 && for f in target/release/*-rs; do [ -f "$f" ] && [ -x "$f" ] && cp "$f" /out/; done; ls /out

# ---- 1b. umapx (UMAP engine) --------------------------------------------------------------
FROM docker.io/library/rust:1-bookworm AS umapx-build
WORKDIR /build/umapx
COPY --from=umapx . .
RUN cargo build --release --locked \
 && mkdir /out && cp target/release/umapx /out/

# ---- 2. Python runtime --------------------------------------------------------------------
FROM docker.io/library/python:3.12-slim-bookworm AS runtime
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 \
 && rm -rf /var/lib/apt/lists/*
COPY --from=rust /out/ /usr/local/bin/
COPY --from=umapx-build /out/umapx /usr/local/bin/
# setuptools_scm needs a version without .git
ENV SETUPTOOLS_SCM_PRETEND_VERSION=0+container PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
WORKDIR /app
COPY pyproject.toml setup.py README.md ./
COPY src ./src
# the files behind the ? panels: setup.py packs them into the wheel; the dev stage reads them from /app
COPY docs/doublet_tools.md ./docs/doublet_tools.md
COPY docs/cellstudio ./docs/cellstudio
COPY docs/benchmarks/*.md ./docs/benchmarks/
RUN pip install ".[ui,umap]"
RUN useradd --create-home --uid 10001 studio \
 && mkdir -p /data /work && chown studio /work
USER studio
ENV CELLSTUDIO_ALLOW_REMOTE=1 HOME=/home/studio
VOLUME ["/work"]
EXPOSE 8765
ENTRYPOINT ["cellStudio"]
# inside the container 0.0.0.0 is fine; the host decides what to publish (loopback by default)
CMD ["--input", "/data/filtered_feature_bc_matrix.h5", "--outdir", "/work", \
     "--host", "0.0.0.0", "--port", "8765", "--no-browser"]

# ---- 3. dev: editable install, /app/src is meant to be bind-mounted --------------------------
FROM runtime AS dev
USER root
RUN pip uninstall -y cellTools && pip install -e ".[ui,umap]"
USER studio
