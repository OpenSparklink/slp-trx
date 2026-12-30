#!/bin/sh
# Preserve the caller's working directory for --config, --out and --cache.
set -eu
base=$(CDPATH='' cd -P -- "$(dirname -- "$0")" && pwd)
for py in "${SLP_PYTHON:-$base/.venv/bin/python3}" python3 "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3"; do
    if "$py" -B -c 'import numpy' >/dev/null 2>&1; then
        export PYTHONPATH="$base${PYTHONPATH:+:$PYTHONPATH}"
        case "${1:-}" in
            trx) shift; exec "$py" -B -m slp_trx "$@" ;;
            tx|rx|demo|range|sense|stitch|matrix|sweep|rtl|analog|all|check) exec "$py" -B -m slp_trx "$@" ;;
            --test) shift; exec "$py" -B -m unittest discover -s "$base/tests" "$@" ;;
            --verify) shift; exec "$py" -B -m slp_tx.verify "$@" ;;
            --package) shift; exec "$py" -B "$base/tools/package.py" "$@" ;;
            *) exec "$py" -B -m slp_tx "$@" ;;
        esac
    fi
done
printf '%s\n' 'Python 3 with NumPy required. See README.md.' >&2
exit 1
