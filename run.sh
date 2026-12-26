#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in constant capture direct width; do python3 -B "$f.py"; done
