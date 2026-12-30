#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export NXF_VER="${NXF_VER:-25.04.8}" NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export NXF_OPTS="${NXF_OPTS:--Xmx2g -XX:ActiveProcessorCount=$(nproc | awk '{ print ($1 < 64 ? $1 : 64) }')}"
exec /opt/viafoundry/nextflow/nextflow run "$here/main.nf" "$@"
