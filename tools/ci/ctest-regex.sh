#!/usr/bin/env bash
# Prints the ctest regex, ^(A|B|...)$, matching every test named in the list
# files given (tests/known-red.txt, tests/ci-excluded.txt): one name per line,
# `#` starts a comment. With no names it prints a regex that matches no test.
set -euo pipefail
names="$(sed -e 's/#.*//' "$@" | awk 'NF { print $1 }' | paste -sd'|' -)"
if [[ -z "${names}" ]]; then
	echo '^$'
else
	echo "^(${names})\$"
fi
