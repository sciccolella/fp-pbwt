#!/bin/bash
# fetch_zenodo.sh -- download the 150k-haplotype panel and its query sets from the Zenodo deposit and verify them.
#
#   ZENODO_RECORD=<record id> bash data/fetch_zenodo.sh [DEST]        (DEST defaults to $FP_DATA/150k)
#
# The deposit holds five files (see data/zenodo_checksums.tsv): the panel (150,000 haplotypes x 1,074,456 biallelic sites,
# BCF + index) and nested query sets of 10, 1000, 10000 and 50000 haplotypes over the same sites.  ZENODO_RECORD is a placeholder
# until the deposit is public: set it, or put the files in a directory and point FP_PANEL_DIR at it (the checksums are still verified).
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
ZENODO_RECORD=${ZENODO_RECORD:-TODO}
DEST=${1:-${FP_PANEL_DIR:-$FP_DATA/150k}}
mkdir -p "$DEST"
while IFS=$'\t' read -r file sha bytes; do
  case $file in ''|file|'#'*) continue;; esac
  if [ ! -s "$DEST/$file" ]; then
    [ "$ZENODO_RECORD" != TODO ] || { echo "$file is missing in $DEST and ZENODO_RECORD is not set (the deposit is not public yet)" >&2; exit 1; }
    curl -sS --fail -C - -o "$DEST/$file.part" "https://zenodo.org/records/$ZENODO_RECORD/files/$file?download=1"
    mv "$DEST/$file.part" "$DEST/$file"
  fi
  [ "$(stat -c %s "$DEST/$file")" = "$bytes" ] || { echo "size mismatch: $file" >&2; exit 1; }
  got=$(sha256sum "$DEST/$file" | cut -d' ' -f1)
  [ "$got" = "$sha" ] || { echo "sha256 mismatch: $file ($got != $sha)" >&2; exit 1; }
  echo "ok $file"
done < "$HERE/zenodo_checksums.tsv"
