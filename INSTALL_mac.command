#!/bin/bash
# Mitolysosome quantifier - one-time setup for macOS. Double-click to run.
# Everything goes in one private folder, plus an app in ~/Applications.
# Run it again to update or repair.
set -euo pipefail
SRC="$(cd "$(dirname "$0")" && pwd)"
DEST="$HOME/Library/Application Support/MitolysosomeQuantifier"
APP="$HOME/Applications/Mitolysosome Quantifier.app"
LOG="$HOME/Library/Logs/MitolysosomeQuantifier.log"

finish() {
    code=$?
    if [ "$code" -ne 0 ]; then
        echo
        echo "  [X] Setup did not finish. The lines above say why."
        echo "      Check the internet connection, then double-click this file again."
    fi
    echo
    read -r -p "  Press Return to close. " _ || true
}
trap finish EXIT

echo
echo "  Mitolysosome quantifier - setup"
echo "  Downloads several hundred MB the first time, so allow 10 minutes or more
  on a slow connection. Nothing to type."
echo
mkdir -p "$DEST/bin" "$HOME/Applications" "$HOME/Library/Logs"

# uv fetches a private Python, so none has to be installed beforehand.
export UV_PYTHON_INSTALL_DIR="$DEST/python"
UV="$DEST/bin/uv"
if [ ! -x "$UV" ]; then
    echo "  1/3  Downloading the installer helper (uv)..."
    curl -LsSf https://astral.sh/uv/install.sh -o "$DEST/uv-install.sh"
    UV_UNMANAGED_INSTALL="$DEST/bin" sh "$DEST/uv-install.sh" --quiet
    rm -f "$DEST/uv-install.sh"
fi

echo "  2/3  Installing Python and packages..."
rm -rf "$DEST/mitolyso"
cp -R "$SRC/mitolyso" "$SRC/run_mitolyso.py" "$SRC/requirements.txt" "$DEST/"
[ -x "$DEST/.venv/bin/python" ] || \
    "$UV" venv --quiet --managed-python --python 3.12 "$DEST/.venv"
"$UV" pip install --python "$DEST/.venv/bin/python" -r "$DEST/requirements.txt"

echo "  3/3  Creating the app..."
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
cp "$SRC/assets/icon.icns" "$APP/Contents/Resources/icon.icns"
cat > "$APP/Contents/Info.plist" <<'PLIST'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>Mitolysosome Quantifier</string>
<key>CFBundleIdentifier</key><string>org.mitolysosome.quantifier</string>
<key>CFBundleExecutable</key><string>launch</string>
<key>CFBundleIconFile</key><string>icon</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>CFBundleShortVersionString</key><string>1.0</string>
<key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
{
    echo '#!/bin/bash'
    printf 'DEST=%q\nLOG=%q\n' "$DEST" "$LOG"
    cat <<'LAUNCH'
if [ ! -x "$DEST/.venv/bin/python" ]; then
    osascript -e 'display alert "Mitolysosome Quantifier is not installed" message "Double-click INSTALL_mac.command again."'
    exit 1
fi
export MITOLYSO_APP=1
cd "$HOME"
exec "$DEST/.venv/bin/python" "$DEST/run_mitolyso.py" > "$LOG" 2>&1
LAUNCH
} > "$APP/Contents/MacOS/launch"
chmod +x "$APP/Contents/MacOS/launch"

echo
echo "  Done. Open \"Mitolysosome Quantifier\" from the Finder window that"
echo "  just appeared, or from Launchpad/Spotlight. Drag it to the Dock to keep it handy."
echo "  The first start can take up to a minute."
open -R "$APP" || true
