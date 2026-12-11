# syntax=docker/dockerfile:1
# Pin PIXI_IMAGE by version or digest in CI/release builds.
ARG PIXI_IMAGE=ghcr.io/prefix-dev/pixi:latest
ARG UBUNTU_IMAGE=ubuntu:24.04
ARG BIOENV_VERSION=0.3.0
ARG LOCK_SHA=unknown
# Docker forwards HTTP_PROXY and HTTPS_PROXY as predefined build arguments.

FROM ${UBUNTU_IMAGE} AS base-os
RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        ca-certificates locales tzdata fontconfig fonts-noto-cjk tini procps file \
        unzip bzip2 xz-utils less bash coreutils python3 \
    && locale-gen en_US.UTF-8 \
    && locale -a | grep -qi '^c\.utf8$' \
    && existing_user="$(getent passwd 1000 | cut -d: -f1)" \
    && if [ -n "$existing_user" ]; then userdel "$existing_user"; fi \
    && existing_group="$(getent group 1000 | cut -d: -f1)" \
    && if [ -n "$existing_group" ]; then groupmod -n analyst "$existing_group"; else groupadd --gid 1000 analyst; fi \
    && useradd --uid 1000 --gid 1000 --create-home --shell /bin/bash analyst \
    && install -d -o analyst -g analyst /workspace /scratch \
    && install -d -m 0755 /refs /etc/profile.d \
    && printf '%s\n' '[ -n "${BASH_VERSION:-}" ] && [ -r /opt/bioenv/scripts/env.sh ] && . /opt/bioenv/scripts/env.sh' > /etc/profile.d/bioenv.sh \
    && chmod 0644 /etc/profile.d/bioenv.sh \
    && rm -rf /var/lib/apt/lists/*
ENV BIOENV_ROOT=/opt/bioenv \
    PATH=/opt/bioenv/.pixi/envs/bio/bin:/opt/bioenv/bin:$PATH \
    JUPYTER_PATH=/opt/bioenv/share/jupyter \
    LANG=C.UTF-8 LC_ALL=C.UTF-8 TZ=Asia/Shanghai \
    MPLBACKEND=Agg QT_QPA_PLATFORM=offscreen \
    XDG_CACHE_HOME=/tmp/.cache \
    NUMBA_CACHE_DIR=/tmp/.cache/numba \
    MPLCONFIGDIR=/tmp/.cache/matplotlib \
    FONTCONFIG_CACHE=/tmp/.cache/fontconfig \
    PIXI_CACHE_DIR=/tmp/.cache/pixi \
    UV_CACHE_DIR=/tmp/.cache/uv \
    HOME=/home/analyst
USER analyst
WORKDIR /workspace
ENTRYPOINT ["/usr/bin/tini", "--", "/opt/bioenv/scripts/entrypoint.sh"]
CMD ["sleep", "infinity"]

FROM ${PIXI_IMAGE} AS builder-core
ARG BIOENV_VERSION
ENV PIXI_NO_SYMBOLIC_LINKS=true PYTHONDONTWRITEBYTECODE=1
WORKDIR /opt/bioenv
COPY pixi.toml pixi.lock ./
RUN pixi install --locked -e bio
RUN pixi install --locked -e qc && pixi install --locked -e align && pixi install --locked -e rnaquant
RUN pixi install --locked -e fetch && pixi install --locked -e wf
RUN pixi run --locked -e bio python -m ipykernel install --prefix /opt/bioenv --name python3 \
    && pixi run --locked -e bio Rscript --vanilla -e \
        'IRkernel::installspec(name="ir", displayname="R 4.5 (bio)", prefix="/opt/bioenv")'
COPY tools.yaml ./
COPY scripts/ ./scripts/
COPY tests/ ./tests/
RUN <<'BUILD'
set -eu
.pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier core
.pixi/envs/bio/bin/python scripts/gen_manifest.py --tier core --version "$BIOENV_VERSION"
chmod +x scripts/bioenv scripts/entrypoint.sh
ln -s ../scripts/bioenv bin/bioenv
install -m 0755 "$(command -v pixi)" bin/pixi
.pixi/envs/bio/bin/python - <<'PY'
import json
from pathlib import Path

for name in ("python3", "ir"):
    path = Path("share/jupyter/kernels") / name / "kernel.json"
    spec = json.loads(path.read_text())
    spec["argv"][:0] = ["/opt/bioenv/bin/bioenv", "run", "bio", "--"]
    path.write_text(json.dumps(spec, indent=2) + "\n")
PY
pixi clean cache --yes
BUILD

FROM builder-core AS builder-full
RUN pixi install --locked -e r-legacy && pixi install --locked -e variant && pixi install --locked -e epi
RUN pixi install --locked -e seq && pixi install --locked -e asm && pixi install --locked -e longread
RUN pixi install --locked -e gatk && pixi install --locked -e meta && pixi install --locked -e hic
RUN <<'BUILD'
set -eu
PATH="/opt/bioenv/.pixi/envs/bio/bin:$PATH" pixi run --locked -e r-legacy Rscript --vanilla -e \
    'IRkernel::installspec(name="ir-legacy", displayname="R 4.3 (r-legacy)", prefix="/opt/bioenv")'
.pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier full
.pixi/envs/bio/bin/python scripts/gen_manifest.py --tier full --version "$BIOENV_VERSION"
.pixi/envs/bio/bin/python - <<'PY'
import json
from pathlib import Path

path = Path("share/jupyter/kernels/ir-legacy/kernel.json")
spec = json.loads(path.read_text())
spec["argv"][:0] = ["/opt/bioenv/bin/bioenv", "run", "r-legacy", "--"]
path.write_text(json.dumps(spec, indent=2) + "\n")
PY
pixi clean cache --yes
BUILD

FROM builder-full AS builder-dl
RUN pixi install --locked -e dl \
    && .pixi/envs/bio/bin/python scripts/gen_wrappers.py --tier dl \
    && .pixi/envs/bio/bin/python scripts/gen_manifest.py --tier dl --version "$BIOENV_VERSION" \
    && pixi clean cache --yes

FROM base-os AS core
ARG BIOENV_VERSION
ARG LOCK_SHA
COPY --from=builder-core /opt/bioenv /opt/bioenv
ENV BIOENV_TIER=core BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-core" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Bioinformatics analysis and core CLI environments" \
      org.opencontainers.image.revision="${LOCK_SHA}"

FROM base-os AS dl
ARG BIOENV_VERSION
ARG LOCK_SHA
COPY --from=builder-dl /opt/bioenv /opt/bioenv
ENV BIOENV_TIER=dl BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-dl" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Full bioinformatics environments and CPU deep learning" \
      org.opencontainers.image.revision="${LOCK_SHA}"

FROM base-os AS full
ARG BIOENV_VERSION
ARG LOCK_SHA
COPY --from=builder-full /opt/bioenv /opt/bioenv
ENV BIOENV_TIER=full BIOENV_VERSION=${BIOENV_VERSION}
LABEL org.opencontainers.image.title="bioenv-full" \
      org.opencontainers.image.version="${BIOENV_VERSION}" \
      org.opencontainers.image.description="Full bioinformatics analysis and CLI environments" \
      org.opencontainers.image.revision="${LOCK_SHA}"
