#!/bin/sh
# Runs every deck of a decks directory with a dftb+ binary and checks its output: a deck directory
# holds dftb_in.hsd (with @SLAKOS@ for the directory holding mio-1-1/) and `expected`, extended
# regular expressions, one per line, each of which must match a line of the output (stdout and
# stderr). Decks named refuse_* must stop with an error (exit status not 0), all others must finish
# (exit status 0).
#   decks.sh <dftb+ binary> <dir holding mio-1-1/> <decks directory> <work directory> [deck ...]
# RUNNER (environment): command the binary is started with (e.g. an MPI launcher), default none.
# Exit status: number of failed decks.
[ $# -ge 4 ] || { sed -n '2,8p' "$0" >&2; exit 2; }
dftb=$1; slakos=$2; decks=$3; work=$4; shift 4
[ $# -gt 0 ] || set -- $(cd "$decks" && ls -d */ | tr -d /)
failures=0
for deck in "$@"; do
  dir=$work/$deck
  rm -rf "$dir"; mkdir -p "$dir"
  sed "s|@SLAKOS@|$slakos|" "$decks/$deck/dftb_in.hsd" > "$dir/dftb_in.hsd"
  (cd "$dir" && ${RUNNER:-} "$dftb" > out 2>&1); status=$?
  case $deck in
    refuse_*) [ $status -ne 0 ]; statusOk=$? ;;
    *) [ $status -eq 0 ]; statusOk=$? ;;
  esac
  missing=""
  while IFS= read -r pattern || [ -n "$pattern" ]; do
    grep -Eq -- "$pattern" "$dir/out" || missing="$missing [$pattern]"
  done < "$decks/$deck/expected"
  if [ $statusOk -eq 0 ] && [ -z "$missing" ]; then
    echo "pass: $deck"
  else
    echo "FAIL: $deck (exit status $status; not found:$missing)"
    grep -E -m3 "ERROR|rror" "$dir/out" | sed 's/^/  /'
    failures=$((failures + 1))
  fi
done
echo "$failures failure(s)"
exit $failures
