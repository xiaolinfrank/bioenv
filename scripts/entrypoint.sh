#!/usr/bin/env bash
set -eo pipefail

bioenv_script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=scripts/env.sh
source "$bioenv_script_dir/env.sh"

exec "$@"
