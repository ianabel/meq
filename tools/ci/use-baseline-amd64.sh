#!/usr/bin/env bash
# Puts a GitHub ubuntu-26.04 runner on the distribution's baseline amd64
# packages, the ones the development machine runs.
#
#   tools/ci/use-baseline-amd64.sh [package...]
#
# A DIAGNOSIS TOOL, NOT USED BY THE BUILD JOBS. The runner image selects the
# amd64v3 builds of the distribution's packages
# (/etc/apt/apt.conf.d/90arch-variant, x86-64-v3: AVX2 and FMA). Swapping a
# runtime back to its baseline build is how a runner-only red is bisected to
# the package it depends on; CI itself keeps the image's packages, since a
# test that passes only on one build of the C runtime is a MEQ portability
# defect and the runner is where it shows (tests/known-red.txt, its
# runner-only section, and TODO).
#
# Removes the variant setting, then reinstalls the named packages (default:
# the C and C++ runtimes) as baseline builds. Everything apt installs after it
# is baseline too.

set -euo pipefail

if [[ $# -eq 0 ]]; then
	set -- libc6 libstdc++6 libgcc-s1 libgomp1
fi

grep -rl -i 'variant' /etc/apt/apt.conf.d/ | xargs -r sudo rm -fv
sudo apt-get update
sudo apt-get install -y --reinstall --allow-downgrades "$@"
apt-cache policy libc6 | sed -n '1,3p' || true
