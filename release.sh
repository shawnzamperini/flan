#!/usr/bin/env bash
#
# Makes a Flan release: picks the next date-based version YEAR.MONTH.N,
# sets it as the fallback version in CMakeLists.txt, commits that, and
# makes the annotated tag vYEAR.MONTH.N. It doesn't push; it prints the
# command to do so, which also makes the GitHub Release
# (.github/workflows/release.yml).
#
# N is one more than the highest existing tag for this month, or 0 if
# there is none. The month has no leading zero (2027.1.0, not 2027.01.0):
# config.h writes the version parts as integer literals, and 08 or 09
# would be invalid octal.
#
# Usage: ./release.sh [--dry-run]
#   --dry-run  print the version it would make and change nothing
#
# See "Making a release" in docs-site/docs/developer/contributing.md.

set -euo pipefail

dry_run=false
case "${1:-}" in
    "") ;;
    --dry-run) dry_run=true ;;
    *) echo "Usage: $0 [--dry-run]" >&2; exit 1 ;;
esac

cd "$(git rev-parse --show-toplevel)"

# Releases are made from a clean main, so the tag describes exactly what
# is in the repository
branch=$(git rev-parse --abbrev-ref HEAD)
if [[ "$branch" != "main" ]]; then
    echo "On branch '$branch'; releases are made from main." >&2
    exit 1
fi
if ! git diff --quiet HEAD -- || [[ -n "$(git ls-files --others --exclude-standard)" ]]; then
    echo "The working tree has uncommitted changes; commit or stash them first." >&2
    exit 1
fi

# Tags made elsewhere count too, or N could repeat one already used. Not
# being able to reach the remote isn't fatal, but say so.
if ! git fetch --tags --quiet origin 2>/dev/null; then
    echo "Warning: couldn't fetch tags from origin; using local tags only." >&2
fi

year=$(date +%Y)
month=$(date +%-m)
prefix="v${year}.${month}."

# Highest N among this month's tags (vYEAR.MONTH.N exactly)
last_n=-1
while read -r tag; do
    n=${tag#"$prefix"}
    if [[ "$n" =~ ^[0-9]+$ ]] && (( n > last_n )); then
        last_n=$n
    fi
done < <(git tag --list "${prefix}*")

version="${year}.${month}.$((last_n + 1))"
tag="v${version}"

if $dry_run; then
    echo "Next release: $tag (dry run, nothing changed)"
    exit 0
fi

# Set the fallback version, committing only if it changed (it may already
# be right if it was set by hand)
sed -i -E "s/^project\(flan VERSION [0-9.]+\)/project(flan VERSION ${version})/" CMakeLists.txt
if ! grep -q "^project(flan VERSION ${version})" CMakeLists.txt; then
    echo "Couldn't set the version in CMakeLists.txt (no 'project(flan VERSION ...)' line)." >&2
    exit 1
fi
if ! git diff --quiet -- CMakeLists.txt; then
    git commit --quiet -m "Release ${version}" -- CMakeLists.txt
fi

git tag -a "$tag" -m "Flan ${version}"

echo "Tagged $(git rev-parse --short HEAD) as $tag."
echo "To publish it and make the GitHub Release:"
echo "    git push origin main $tag"
