#!/usr/bin/env bash
# Build poster.pdf (48 x 36 in, one page) and poster-preview.png from poster.html.
# Needs a Chromium browser (Edge or Chrome) and, for the checks and the preview,
# poppler's pdfinfo/pdftoppm. Run from anywhere:  bash docs/poster/build.sh
# Override the browser with BROWSER=/path/to/msedge-or-chrome.
# The build stops if the layout guard in poster.html reports an overflow or an
# unfilled placeholder; FORCE=1 builds anyway (for inspecting the problem).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"

if [ -z "${BROWSER:-}" ]; then
  # Edge first: on the author's Windows machine Chrome's headless print exits early (code 21).
  for c in "/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe" \
           "/c/Program Files/Microsoft/Edge/Application/msedge.exe" \
           "/c/Program Files/Google/Chrome/Application/chrome.exe" \
           "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" \
           "$(command -v microsoft-edge || true)" "$(command -v google-chrome || true)" \
           "$(command -v chromium || true)"; do
    if [ -n "$c" ] && [ -x "$c" ]; then BROWSER="$c"; break; fi
  done
fi
[ -n "${BROWSER:-}" ] || { echo "No Edge/Chrome found; set BROWSER=..." >&2; exit 1; }

profile="$(mktemp -d)"
trap 'rm -rf "$profile"' EXIT
topath() { cygpath -m "$1" 2>/dev/null || echo "$1"; }
url="file:///$(topath "$here")/poster.html"
url="${url/file:\/\/\/\//file:///}"
flags=(--headless=new --disable-gpu --no-first-run --user-data-dir="$(topath "$profile")"
       --virtual-time-budget=10000)

# layout guard: poster.html sets <html data-fit="ok"> only if nothing overflows
fit="$("$BROWSER" "${flags[@]}" --window-size=3456,2592 --dump-dom "$url" 2>/dev/null \
       | grep -o 'data-fit="[^"]*"' | head -1 || true)"
if [ "$fit" != 'data-fit="ok"' ]; then
  echo "ERROR: layout check failed: ${fit:-no result}" >&2
  [ -n "${FORCE:-}" ] || exit 1
fi

rm -f poster.pdf
"$BROWSER" "${flags[@]}" --no-pdf-header-footer --print-to-pdf="$(topath "$here")/poster.pdf" \
  "$url" >/dev/null 2>&1
[ -s poster.pdf ] || { echo "PDF not written" >&2; exit 1; }
echo "wrote poster.pdf"

if command -v pdfinfo >/dev/null 2>&1; then
  info="$(pdfinfo poster.pdf)"
  echo "$info" | grep -E "^(Pages|Page size):"
  echo "$info" | grep -qE "^Pages: +1$" || { echo "ERROR: more than one page" >&2; exit 1; }
fi
if command -v pdftoppm >/dev/null 2>&1; then
  pdftoppm -png -r 40 -singlefile poster.pdf poster-preview
  echo "wrote poster-preview.png (40 dpi)"
fi
