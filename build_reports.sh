#!/usr/bin/env bash
# Rebuild the PDF report, the one-page summary and the proposal from their Markdown sources.
# Needs pandoc (>= 3) and XeLaTeX. Set MAINFONT/SANSFONT if the FreeFont family is not installed.
set -euo pipefail
cd "$(dirname "$0")"
MAINFONT="${MAINFONT:-FreeSerif}"
SANSFONT="${SANSFONT:-FreeSans}"
build() {   # build <name> <margin> <fontsize> [extra pandoc options]
  # the appendix starts on a new page in the PDF only
  sed 's/^## Appendix/\\clearpage\\floatplacement{figure}{H}\n\n## Appendix/' "$1.md" | \
  pandoc -f markdown+lists_without_preceding_blankline -o "$1.pdf" --pdf-engine=xelatex \
    --lua-filter=pandoc/small.lua --lua-filter=pandoc/tables.lua -H pandoc/floats.tex \
    --resource-path=. -V geometry:a4paper,margin="$2" -V fontsize="$3" \
    -V mainfont="$MAINFONT" -V sansfont="$SANSFONT" \
    -V colorlinks=true -V linkcolor=black -V urlcolor=NavyBlue "${@:4}"
}
build technical_report 2cm 11pt
build research_summary 1.6cm 10pt -V pagestyle=empty
build research_proposal 2cm 11pt
echo "built technical_report.pdf, research_summary.pdf and research_proposal.pdf"
