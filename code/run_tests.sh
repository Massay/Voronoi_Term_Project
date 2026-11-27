#!/bin/sh
# Run the checkpoint tests. Uses pytest when it is installed, otherwise the
# built-in runner (no dependencies). Extra arguments go to pytest, e.g.
#   ./run_tests.sh -k primitives
set -e
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python3}"
if "$PYTHON" -c "import pytest" 2>/dev/null; then
    exec "$PYTHON" -m pytest tests/test_checkpoints.py -v "$@"
fi
if [ "$#" -gt 0 ]; then
    echo "run_tests.sh: pytest is not installed, so arguments ($*) are ignored" >&2
fi
exec "$PYTHON" -m tests.test_checkpoints
