#!/usr/bin/env bash
set -euo pipefail
if find . -name '*:Zone.Identifier' -not -path './.git/*' | grep -q .; then
  echo "FAIL: Zone.Identifier sidecar detected"
  exit 1
fi
python3 - <<'PY'
import glob, xml.etree.ElementTree as ET
for f in glob.glob("*_context.xml"):
    ET.parse(f)
    print(f"XML_OK: {f}")
PY
echo "PRECHECK_PASS"
