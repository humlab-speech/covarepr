#!/bin/sh
# Usage: run.sh <script> [timeout_seconds]   (script must be in tools/matlab)
# The MATLAB sources are a separate checkout: set COVAREP_DIR if it is not next to this package.
set -e
here=$(cd "$(dirname "$0")" && pwd)
COVAREP_DIR=$(cd "${COVAREP_DIR:-$here/../../../covarep}" && pwd)
export COVAREP_DIR
matlab=${MATLAB:-/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab}
cd "$COVAREP_DIR"
# perl exits 0 when exec fails unless told otherwise, which would let a '&&' chain carry on
[ -x "$matlab" ] || { echo "run.sh: MATLAB not found at $matlab (volume mounted? or set MATLAB=...)" >&2; exit 127; }
exec perl -e 'alarm shift; exec @ARGV; die "run.sh: cannot start $ARGV[0]: $!\n"' "${2:-900}" "$matlab" -nodesktop -nojvm \
  -batch "cd('$COVAREP_DIR'); run('startup.m'); stale = strsplit(path, pathsep); stale = stale(startsWith(stale, fullfile('$COVAREP_DIR', 'rpkg'))); if ~isempty(stale), rmpath(stale{:}); end; addpath('$here'); $1" < /dev/null
