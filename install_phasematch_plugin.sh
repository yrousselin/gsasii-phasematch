#!/bin/bash
# Installs / updates the phase search (search-match) plugin in GSAS-II -- macOS/Linux
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$HOME/.GSASII/exports"
mkdir -p "$DEST"
cp "$HERE"/G2export_PhaseMatch.py "$HERE"/pm_*.py "$HERE"/csd_pm_worker.py "$DEST/"
echo "Files copied to $DEST"
PY="$HOME/g2main/bin/python"
[ -x "$PY" ] || PY="$(command -v python3)"
echo "Installing the gemmi module (symmetry of COD files without operators)…"
"$PY" -m pip install --quiet gemmi || echo "gemmi not installed: a few percent of the COD entries will be skipped"
cat <<MSG

To build the index from the CSD (once):
  $PY $DEST/pm_index.py build --csd
To add the COD to the index (once):
  $PY $DEST/pm_index.py cod-sync          # local copy of the CIF files in ~/COD/cif (long the first time)
  $PY $DEST/pm_index.py build --cod       # line calculation, can be resumed
Later updates: run the same commands again.
Restart GSAS-II: Export -> Entire project as -> (user) Phase search (search-match)
MSG
