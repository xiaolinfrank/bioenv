PYTHON ?= python3
PIXI ?= pixi
DOCKER ?= docker
IMAGE ?= bioenv
BIOENV_VERSION ?= 0.5.0
PLATFORM ?=
DIST ?= dist
LOCK_SHA := $(shell if command -v sha256sum >/dev/null 2>&1; then sha256sum pixi.lock; else shasum -a 256 pixi.lock; fi | cut -c1-12)
APT_MIRROR ?=
BIOCONDUCTOR_MIRROR ?=
BUILD_FLAGS = $(if $(PLATFORM),--platform $(PLATFORM)) $(if $(APT_MIRROR),--build-arg APT_MIRROR=$(APT_MIRROR)) $(if $(BIOCONDUCTOR_MIRROR),--build-arg BIOCONDUCTOR_MIRROR=$(BIOCONDUCTOR_MIRROR)) --build-arg BIOENV_VERSION=$(BIOENV_VERSION) --build-arg LOCK_SHA=$(LOCK_SHA)
RUN_FLAGS = $(if $(PLATFORM),--platform $(PLATFORM)) --rm --network none --read-only --tmpfs /tmp:rw,nosuid,nodev,mode=1777

.DEFAULT_GOAL := validate
.PHONY: lock validate build-slim build-core build-full build-dl test-slim test-core test-full test-dl export-slim export-core export-full shell-slim shell-core clean

lock:
	$(PIXI) lock

validate:
	@set -eu; \
	root=$$(mktemp -d "$${TMPDIR:-/tmp}/bioenv-validate.XXXXXX"); \
	trap 'rm -rf "$$root"' EXIT; \
	PYTHONPYCACHEPREFIX="$$root/pycache" $(PYTHON) -m py_compile scripts/*.py scripts/bioenv tests/*.py; \
	export PYTHONDONTWRITEBYTECODE=1; \
	bash -n scripts/env.sh scripts/entrypoint.sh; \
	for tier in slim core full dl; do \
	  stage="$$root/$$tier"; \
	  $(PYTHON) scripts/gen_wrappers.py --manifest pixi.toml --tools tools.yaml --tier "$$tier" --dry-run --bioenv-root "$$stage"; \
	  for path in "$$stage"/bin/* "$$stage"/activate/*.sh; do [ -e "$$path" ] && bash -n "$$path"; done; \
	  for platform in linux-64 linux-aarch64; do \
	    $(PYTHON) scripts/gen_manifest.py --tools tools.yaml --lock pixi.lock --tier "$$tier" --platform "$$platform" --bioenv-root "$$stage"; \
	    BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv info --json > "$$stage/info.json"; \
	    if [ "$$tier" = "slim" ]; then \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv which node > /dev/null; \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv which STAR | grep -q "Compute tier: core"; \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv which vina | grep -q "Compute tier: full"; \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv list --remote --json > "$$stage/remote.json"; \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv run slim -- bash -c 'test "$$1" = "space * ; literal"' bash 'space * ; literal'; \
	    else \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv which fastp > /dev/null; \
	      BIOENV_ROOT="$$stage" $(PYTHON) scripts/bioenv run bio -- bash -c 'test "$$1" = "space * ; literal"' bash 'space * ; literal'; \
	    fi; \
	  done; \
	done

build-slim build-core build-full build-dl: build-%:
	$(DOCKER) build $(BUILD_FLAGS) --target $* -t $(IMAGE):$(BIOENV_VERSION)-$* .

test-slim test-core test-full test-dl: test-%:
	$(DOCKER) run $(RUN_FLAGS) $(IMAGE):$(BIOENV_VERSION)-$* python /opt/bioenv/tests/smoke_test.py
	$(DOCKER) run $(RUN_FLAGS) $(IMAGE):$(BIOENV_VERSION)-$* python /opt/bioenv/tests/functional_test.py

export-slim export-core export-full: export-%:
	mkdir -p "$(DIST)"
	$(DOCKER) save $(IMAGE):$(BIOENV_VERSION)-$* --output "$(DIST)/$(IMAGE)-$(BIOENV_VERSION)-$*-$(LOCK_SHA).tar"

shell-slim shell-core: shell-%:
	$(DOCKER) run $(RUN_FLAGS) -it -v "$(CURDIR)/workspace:/workspace" -v "$(CURDIR)/refs:/refs:ro" $(IMAGE):$(BIOENV_VERSION)-$* bash

clean:
	rm -f "$(DIST)/$(IMAGE)-$(BIOENV_VERSION)-slim-$(LOCK_SHA).tar" "$(DIST)/$(IMAGE)-$(BIOENV_VERSION)-core-$(LOCK_SHA).tar" "$(DIST)/$(IMAGE)-$(BIOENV_VERSION)-full-$(LOCK_SHA).tar"
