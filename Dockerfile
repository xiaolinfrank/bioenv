# syntax=docker/dockerfile:1
# Pin PIXI_IMAGE by version or digest in CI/release builds.
ARG PIXI_IMAGE=ghcr.io/prefix-dev/pixi:latest
ARG UBUNTU_IMAGE=ubuntu:24.04
ARG APT_MIRROR=
ARG BIOCONDUCTOR_MIRROR=
ARG BIOENV_VERSION=0.5.0
ARG LOCK_SHA=unknown
# Docker forwards HTTP_PROXY and HTTPS_PROXY as predefined build arguments.

FROM ${PIXI_IMAGE} AS pixi-bin

FROM ${UBUNTU_IMAGE} AS base-os
ARG APT_MIRROR
RUN if [ -n "$APT_MIRROR" ] && [ -f /etc/apt/sources.list.d/ubuntu.sources ]; then \
        sed -i -E "s#https?://(ports|archive|security)\.ubuntu\.com#http://${APT_MIRROR}#g" /etc/apt/sources.list.d/ubuntu.sources; \
    fi \
    && apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        ca-certificates curl locales tzdata fontconfig fonts-noto-cjk tini procps file \
        unzip bzip2 xz-utils less bash coreutils python3 \
    && locale-gen en_US.UTF-8 \
    && locale -a | grep -qi '^c\.utf8$' \
    && existing_user="$(getent passwd 1000 | cut -d: -f1)" \
    && if [ -n "$existing_user" ]; then userdel "$existing_user"; fi \
    && existing_group="$(getent group 1000 | cut -d: -f1)" \
    && if [ -n "$existing_group" ]; then groupmod -n analyst "$existing_group"; else groupadd --gid 1000 analyst; fi \
    && useradd --uid 1000 --gid 1000 --create-home --shell /bin/bash analyst \
    && install -d -o analyst -g analyst /workspace /scratch \
    && install -d -m 0755 /refs /etc/profile.d /opt/bioenv/bin \
    && printf '%s\n' '[ -n "${BASH_VERSION:-}" ] && [ -r /opt/bioenv/scripts/env.sh ] && . /opt/bioenv/scripts/env.sh' > /etc/profile.d/bioenv.sh \
    && chmod 0644 /etc/profile.d/bioenv.sh \
    && rm -rf /var/lib/apt/lists/*
COPY --from=pixi-bin /usr/local/bin/pixi /opt/bioenv/bin/pixi
# Keep XDG_CACHE_HOME and HOME unset during pixi install stages so rattler/Bioconductor
# caches stay in the BuildKit cache mount (/root/.cache/rattler/cache) rather than /tmp.
ENV BIOENV_ROOT=/opt/bioenv \
    PATH=/opt/bioenv/.pixi/envs/bio/bin:/opt/bioenv/bin:$PATH \
    JUPYTER_PATH=/opt/bioenv/share/jupyter \
    LANG=C.UTF-8 LC_ALL=C.UTF-8 TZ=Asia/Shanghai \
    MPLBACKEND=Agg QT_QPA_PLATFORM=offscreen
ENTRYPOINT ["/usr/bin/tini", "--", "/opt/bioenv/scripts/entrypoint.sh"]
CMD ["sleep", "infinity"]

# ---------- Shared Pixi environment layers (isolated from scripts/tools.yaml edits) ----------
FROM base-os AS core-envs
ARG BIOCONDUCTOR_MIRROR
WORKDIR /opt/bioenv
COPY pixi.toml pixi.lock ./
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    set -eu; \
    printf 'user-agent = "Mozilla/5.0"\nconnect-timeout = 30\nretry = 3\nretry-delay = 2\n' > /root/.curlrc; \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    CONDA_PKGS_DIRS=/root/.cache/rattler/cache/bioc_pkgs \
    BIOCONDUCTOR_MIRROR="${BIOCONDUCTOR_MIRROR}" \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e bio; \
    rm -rf /root/.curlrc /tmp/Rtmp*; \
    .pixi/envs/bio/bin/Rscript --vanilla -e 'pkgs <- c("GO.db", "org.Hs.eg.db", "org.Mm.eg.db", "celldex", "TxDb.Hsapiens.UCSC.hg19.knownGene"); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; if (length(missing)) stop("Missing Bioconductor data packages: ", paste(missing, collapse = ", "))'
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e qc \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e align \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e rnaquant
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e fetch \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e wf
RUN /opt/bioenv/bin/pixi run --locked -e bio python -m ipykernel install --prefix /opt/bioenv --name python3 \
    && /opt/bioenv/bin/pixi run --locked -e bio Rscript --vanilla -e \
        'IRkernel::installspec(name="ir", displayname="R 4.5 (bio)", prefix="/opt/bioenv")'

FROM core-envs AS full-envs
ARG BIOCONDUCTOR_MIRROR
WORKDIR /opt/bioenv
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    set -eu; \
    printf 'user-agent = "Mozilla/5.0"\nconnect-timeout = 30\nretry = 3\nretry-delay = 2\n' > /root/.curlrc; \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    CONDA_PKGS_DIRS=/root/.cache/rattler/cache/bioc_pkgs \
    BIOCONDUCTOR_MIRROR="${BIOCONDUCTOR_MIRROR}" \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e r-legacy; \
    rm -rf /root/.curlrc /tmp/Rtmp*; \
    .pixi/envs/r-legacy/bin/Rscript --vanilla -e 'pkgs <- c("GO.db", "org.Hs.eg.db", "org.Mm.eg.db"); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; if (length(missing)) stop("Missing Bioconductor data packages in r-legacy: ", paste(missing, collapse = ", "))'; \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e variant; \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e epi
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e seq \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e asm \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e longread
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e gatk \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e meta \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e hic
RUN PATH="/opt/bioenv/.pixi/envs/bio/bin:$PATH" /opt/bioenv/bin/pixi run --locked -e r-legacy Rscript --vanilla -e \
        'IRkernel::installspec(name="ir-legacy", displayname="R 4.3 (r-legacy)", prefix="/opt/bioenv")'
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e chem \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e bakta \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e checkm2
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e vep \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e sv-manta
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e sc-ext \
    && RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
       PIXI_CACHE_DIR=/root/.cache/rattler/cache \
       /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e assay

FROM full-envs AS dl-envs
WORKDIR /opt/bioenv
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e dl

# ---------- Tier 1: core (6 environments) ----------
FROM core-envs AS core
ARG BIOENV_VERSION
ARG LOCK_SHA
WORKDIR /opt/bioenv
COPY tools.yaml ./
COPY scripts/ ./scripts/
COPY tests/ ./tests/
RUN <<'BUILD'
set -eu
export PYTHONDONTWRITEBYTECODE=1
.pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier core --pixi-bin /opt/bioenv/bin/pixi
.pixi/envs/bio/bin/python scripts/gen_manifest.py --tier core --version "$BIOENV_VERSION"
chmod +x scripts/bioenv scripts/entrypoint.sh
ln -sf ../scripts/bioenv bin/bioenv
.pixi/envs/bio/bin/python - <<'PY'
import json
from pathlib import Path

for name in ("python3", "ir"):
    path = Path("share/jupyter/kernels") / name / "kernel.json"
    spec = json.loads(path.read_text())
    spec["argv"][:0] = ["/opt/bioenv/bin/bioenv", "run", "bio", "--"]
    path.write_text(json.dumps(spec, indent=2) + "\n")
PY
BUILD
ENV XDG_CACHE_HOME=/tmp/.cache \
    NUMBA_CACHE_DIR=/tmp/.cache/numba \
    MPLCONFIGDIR=/tmp/.cache/matplotlib \
    FONTCONFIG_CACHE=/tmp/.cache/fontconfig \
    PIXI_CACHE_DIR=/tmp/.cache/pixi \
    UV_CACHE_DIR=/tmp/.cache/uv \
    HOME=/home/analyst \
    BIOENV_TIER=core BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-core" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Bioinformatics analysis and core CLI environments" \
      org.opencontainers.image.revision="${LOCK_SHA}"
USER analyst
WORKDIR /workspace

# ---------- Tier 2: full (22 environments, shares core-envs layers) ----------
FROM full-envs AS full
ARG BIOENV_VERSION
ARG LOCK_SHA
WORKDIR /opt/bioenv
COPY tools.yaml ./
COPY scripts/ ./scripts/
COPY tests/ ./tests/
RUN <<'BUILD'
set -eu
export PYTHONDONTWRITEBYTECODE=1
.pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier full --pixi-bin /opt/bioenv/bin/pixi
.pixi/envs/bio/bin/python scripts/gen_manifest.py --tier full --version "$BIOENV_VERSION"
chmod +x scripts/bioenv scripts/entrypoint.sh
ln -sf ../scripts/bioenv bin/bioenv
.pixi/envs/bio/bin/python - <<'PY'
import json
from pathlib import Path

for name, env_name in (("python3", "bio"), ("ir", "bio"), ("ir-legacy", "r-legacy")):
    path = Path("share/jupyter/kernels") / name / "kernel.json"
    spec = json.loads(path.read_text())
    spec["argv"][:0] = ["/opt/bioenv/bin/bioenv", "run", env_name, "--"]
    path.write_text(json.dumps(spec, indent=2) + "\n")
PY
BUILD
ENV XDG_CACHE_HOME=/tmp/.cache \
    NUMBA_CACHE_DIR=/tmp/.cache/numba \
    MPLCONFIGDIR=/tmp/.cache/matplotlib \
    FONTCONFIG_CACHE=/tmp/.cache/fontconfig \
    PIXI_CACHE_DIR=/tmp/.cache/pixi \
    UV_CACHE_DIR=/tmp/.cache/uv \
    HOME=/home/analyst \
    BIOENV_TIER=full BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-full" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Full bioinformatics analysis and CLI environments" \
      org.opencontainers.image.revision="${LOCK_SHA}"
USER analyst
WORKDIR /workspace

# ---------- Tier 3: dl (23 environments, shares full-envs layers) ----------
FROM dl-envs AS dl
ARG BIOENV_VERSION
ARG LOCK_SHA
WORKDIR /opt/bioenv
COPY tools.yaml ./
COPY scripts/ ./scripts/
COPY tests/ ./tests/
RUN <<'BUILD'
set -eu
export PYTHONDONTWRITEBYTECODE=1
.pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier dl --pixi-bin /opt/bioenv/bin/pixi
.pixi/envs/bio/bin/python scripts/gen_manifest.py --tier dl --version "$BIOENV_VERSION"
chmod +x scripts/bioenv scripts/entrypoint.sh
ln -sf ../scripts/bioenv bin/bioenv
.pixi/envs/bio/bin/python - <<'PY'
import json
from pathlib import Path

for name, env_name in (("python3", "bio"), ("ir", "bio"), ("ir-legacy", "r-legacy")):
    path = Path("share/jupyter/kernels") / name / "kernel.json"
    spec = json.loads(path.read_text())
    spec["argv"][:0] = ["/opt/bioenv/bin/bioenv", "run", env_name, "--"]
    path.write_text(json.dumps(spec, indent=2) + "\n")
PY
BUILD
ENV XDG_CACHE_HOME=/tmp/.cache \
    NUMBA_CACHE_DIR=/tmp/.cache/numba \
    MPLCONFIGDIR=/tmp/.cache/matplotlib \
    FONTCONFIG_CACHE=/tmp/.cache/fontconfig \
    PIXI_CACHE_DIR=/tmp/.cache/pixi \
    UV_CACHE_DIR=/tmp/.cache/uv \
    HOME=/home/analyst \
    BIOENV_TIER=dl BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-dl" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Full bioinformatics environments and CPU deep learning" \
      org.opencontainers.image.revision="${LOCK_SHA}"
USER analyst
WORKDIR /workspace

# ---------- Tier 0: slim (Agent runtime + lightweight Python/R/Node.js, parallel fork from base-os) ----------
FROM base-os AS slim-env
ARG APT_MIRROR
RUN if [ -n "$APT_MIRROR" ] && [ -f /etc/apt/sources.list.d/ubuntu.sources ]; then \
        sed -i -E "s#https?://(ports|archive|security)\.ubuntu\.com#http://${APT_MIRROR}#g" /etc/apt/sources.list.d/ubuntu.sources; \
    fi \
    && apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        openssh-client rsync tmux patch diffutils lsof tree dnsutils iproute2 netcat-openbsd \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/bioenv
COPY pixi.toml pixi.lock ./
RUN --mount=type=cache,id=bioenv-rattler,target=/root/.cache/rattler/cache \
    RATTLER_CACHE_DIR=/root/.cache/rattler/cache \
    PIXI_CACHE_DIR=/root/.cache/rattler/cache \
    /opt/bioenv/bin/pixi install --locked --run-post-link-scripts -e slim

FROM slim-env AS slim
ARG BIOENV_VERSION
ARG LOCK_SHA
WORKDIR /opt/bioenv
COPY tools.yaml ./
COPY scripts/ ./scripts/
COPY tests/ ./tests/
RUN <<'BUILD'
set -eu
export PYTHONDONTWRITEBYTECODE=1
.pixi/envs/slim/bin/python scripts/gen_wrappers.py --tier slim --pixi-bin /opt/bioenv/bin/pixi
.pixi/envs/slim/bin/python scripts/gen_manifest.py --tier slim --version "$BIOENV_VERSION"
chmod +x scripts/bioenv scripts/entrypoint.sh
ln -sf ../scripts/bioenv bin/bioenv
BUILD
ENV PATH=/opt/bioenv/.pixi/envs/slim/bin:/opt/bioenv/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    XDG_CACHE_HOME=/tmp/.cache \
    NUMBA_CACHE_DIR=/tmp/.cache/numba \
    MPLCONFIGDIR=/tmp/.cache/matplotlib \
    FONTCONFIG_CACHE=/tmp/.cache/fontconfig \
    PIXI_CACHE_DIR=/tmp/.cache/pixi \
    UV_CACHE_DIR=/tmp/.cache/uv \
    NPM_CONFIG_CACHE=/tmp/.cache/npm \
    NPM_CONFIG_PREFIX=/home/analyst/.npm-global \
    PNPM_HOME=/home/analyst/.local/share/pnpm \
    HOME=/home/analyst \
    BIOENV_TIER=slim BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-slim" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Lightweight agent runtime with Python 3.12, base R 4.5, Node.js 22 LTS and remote bioenv catalog" \
      org.opencontainers.image.revision="${LOCK_SHA}"
USER analyst
WORKDIR /workspace
