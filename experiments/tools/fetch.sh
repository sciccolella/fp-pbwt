#!/bin/bash
# fetch.sh -- download the third-party sources listed in pins.tsv into $FP_TOOLS/src and verify them.
# Tarballs are checked against their sha256, git checkouts against the commit id of the pin; a mismatch stops the script.
# Needs: curl, git, tar, sha256sum.  Usage: bash tools/fetch.sh [name ...]   (default: every entry)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
mkdir -p "$FP_TOOLS/src" "$FP_TOOLS/dl"
want=" $* "
while IFS=$'\t' read -r name kind url ref check use; do
  case $name in ''|'#'*) continue;; esac
  [ $# -eq 0 ] || [[ $want == *" $name "* ]] || continue
  dest=$FP_TOOLS/src/$name
  case $kind in
    tarball)
      f=$FP_TOOLS/dl/${url##*/}
      if [ ! -f "$f" ]; then curl -sSL --fail -o "$f.part" "$url"; mv "$f.part" "$f"; fi
      got=$(sha256sum "$f" | cut -d' ' -f1)
      [ "$got" = "$check" ] || { echo "fetch: sha256 mismatch for $f: $got != $check" >&2; exit 1; }
      if [ ! -d "$dest-$ref" ]; then
        mkdir -p "$dest-$ref.part" && tar -xjf "$f" -C "$dest-$ref.part" --strip-components=1 && mv "$dest-$ref.part" "$dest-$ref"
      fi
      echo "fetch: $name $ref ok (sha256 $check)";;
    git)
      if [ ! -d "$dest/.git" ]; then git clone -q "$url" "$dest.part" && mv "$dest.part" "$dest"; fi
      git -C "$dest" fetch -q --tags origin 2>/dev/null || true
      git -C "$dest" checkout -q --detach "$ref"
      got=$(git -C "$dest" rev-parse HEAD)
      [ "$got" = "$check" ] || { echo "fetch: $name: $ref resolves to $got, pin says $check" >&2; exit 1; }
      case $name in htslib-git) git -C "$dest" submodule update -q --init --recursive;; esac
      echo "fetch: $name $ref ok (commit $got)";;
    *) echo "fetch: unknown kind $kind for $name" >&2; exit 1;;
  esac
done < "$HERE/pins.tsv"
