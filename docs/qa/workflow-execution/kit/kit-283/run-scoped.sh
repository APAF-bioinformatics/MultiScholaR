#!/bin/bash
# KIT-283 step one: run one command in its OWN transient cgroup scope, so the cgroup's memory.peak that
# measure.R reads at the end of the run belongs to that run alone (the container-like cross-check, audit M-3).
# Without KIT283_SCOPE=1 (or when the scope cannot be made) the command runs plainly and measure.R reports
# the cgroup figure as "shared job cgroup (not per run)", never as a per-run figure.
# Usage: KIT283_SCOPE=1 run-scoped.sh <command> [arguments...]
set -u
if [ "${KIT283_SCOPE:-0}" = 1 ]; then
    exec sudo -n -E systemd-run --scope --quiet --collect --uid="$(id -u)" --gid="$(id -g)" \
        -p MemoryAccounting=yes --setenv=KIT283_SCOPED=1 "$@"
fi
exec "$@"
