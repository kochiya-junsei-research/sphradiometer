#!/bin/bash
# Compatibility entry point.  Example 03 now has one generation workflow.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
echo "prepare.sh is deprecated; forwarding to generate.sh" >&2
exec "$here/generate.sh" "$@"
