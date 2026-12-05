#!/bin/sh
# Usage: run.sh <script> [timeout_seconds]   (script must be on rpkg/tools/matlab)
# The MATLAB sources are a separate checkout: set COVAREP_DIR if it is not next to this package.
set -e
here=$(cd "$(dirname "$0")" && pwd)
COVAREP_DIR=$(cd "${COVAREP_DIR:-$here/../../../covarep}" && pwd)
export COVAREP_DIR
matlab=${MATLAB:-/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab}
cd "$COVAREP_DIR"
exec perl -e 'alarm shift; exec @ARGV' "${2:-900}" "$matlab" -nodesktop -nojvm \
  -batch "cd('$COVAREP_DIR'); run('startup.m'); addpath('$here'); $1" < /dev/null
