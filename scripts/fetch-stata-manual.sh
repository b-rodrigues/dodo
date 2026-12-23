#!/usr/bin/env bash
set -euo pipefail

# Fetch an official Stata manual PDF (per-chapter or per-command entry) into the
# gitignored local `references/` directory and convert it to both:
#   - references/text/<entry>.txt  (layout-preserved text for Stata tables & syntax)
#   - references/md/<entry>.md     (readable Markdown for prose & searching)
#
# Usage:
#   ./scripts/fetch-stata-manual.sh u11
#   ./scripts/fetch-stata-manual.sh u18 psyntax rsummarize dgenerate rlog
#   ./scripts/fetch-stata-manual.sh --url https://www.stata.com/manuals17/gsm16.pdf gsm16

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PDF_DIR="${ROOT_DIR}/references/pdfs"
TXT_DIR="${ROOT_DIR}/references/text"
MD_DIR="${ROOT_DIR}/references/md"

usage() {
  cat <<'EOF'
Usage:
  fetch-stata-manual.sh <entry> [<entry> ...]
  fetch-stata-manual.sh --url <pdf-url> <name>

Examples:
  fetch-stata-manual.sh u11 u18 psyntax
  fetch-stata-manual.sh rsummarize dgenerate rlog
  fetch-stata-manual.sh --url https://www.stata.com/manuals17/gsm16.pdf gsm16

Notes:
  - <entry> maps to https://www.stata.com/manuals/<entry>.pdf
  - Output is stored under ./references/ (gitignored; never commit StataCorp PDFs
    or verbatim conversions to this repository).
EOF
}

if [[ $# -eq 0 || "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  usage
  exit 0
fi

for cmd in curl pdftotext; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "error: required tool '$cmd' not found (run inside 'nix develop')" >&2
    exit 1
  fi
done

mkdir -p "$PDF_DIR" "$TXT_DIR" "$MD_DIR"

convert_pdf() {
  local name="$1"
  local url="$2"
  local pdf_path="${PDF_DIR}/${name}.pdf"
  local txt_path="${TXT_DIR}/${name}.txt"
  local md_path="${MD_DIR}/${name}.md"

  echo "Fetching ${url} -> ${pdf_path}"
  curl -fsSL --retry 2 "$url" -o "$pdf_path"

  echo "Converting ${name}.pdf -> text (layout-preserved) and markdown"
  pdftotext -layout "$pdf_path" "$txt_path"

  {
    printf '# Stata Manual Reference: `%s`\n\n' "$name"
    printf '> Source: <%s>\n' "$url"
    printf '> Local reference copy only (copyright StataCorp LLC). Do not commit.\n\n'
    printf -- '---\n\n'
    # Convert form-feed page breaks into Markdown horizontal rules and trim trailing spaces.
    pdftotext "$pdf_path" - | sed -e 's/\f/\n---\n\n/g' -e 's/[[:space:]]*$//'
  } > "$md_path"

  echo "Done:"
  echo "  PDF:  ${pdf_path}"
  echo "  Text: ${txt_path}"
  echo "  MD:   ${md_path}"
}

if [[ "$1" == "--url" ]]; then
  if [[ $# -ne 3 ]]; then
    usage >&2
    exit 1
  fi
  convert_pdf "$3" "$2"
  exit 0
fi

for entry in "$@"; do
  name="${entry%.pdf}"
  url="https://www.stata.com/manuals/${name}.pdf"
  convert_pdf "$name" "$url"
done
