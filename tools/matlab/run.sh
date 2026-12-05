#!/bin/sh
# Usage: run.sh <script> [timeout_seconds]   (script must be on rpkg/tools/matlab)
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
matlab=${MATLAB:-/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab}
cd "$root"
exec perl -e 'alarm shift; exec @ARGV' "${2:-900}" "$matlab" -nodesktop -nojvm \
  -batch "cd('$root'); run('startup.m'); addpath('$here'); $1" < /dev/null
