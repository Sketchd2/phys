#!/bin/bash
# Takes logs and density files out of the repository's whole history, every branch at once.
#
#   scripts/slim-history.sh DIRECTORY          rewrites a fresh mirror there and checks it; pushes nothing
#   scripts/slim-history.sh DIRECTORY push     pushes what the first made
#
# Needs git-filter-repo (pip install git-filter-repo; PYTHON says whose). Every commit's name changes,
# so afterwards every clone is made anew: an old one that is pushed from brings it all back.
# DIRECTORY/before.git is the whole of it as it was: keep that somewhere before pushing.
# claude/pc-results is left alone. The PC's runner merges into it, and it is small.
set -euo pipefail
D=$(mkdir -p "$1" && cd "$1" && pwd); PYTHON=${PYTHON:-python3}
URL=${URL:-$(git remote get-url origin)}; ALONE=refs/heads/claude/pc-results
OUT='(\.log|(^|/)runs/.*density-[^/]*\.txt)$'      # the same as the globs below
if [ "${2:-}" != push ]; then
  [ ! -e "$D/before.git" ] || { echo "$D/before.git is there already"; exit 1; }
  git clone -q --mirror "$URL" "$D/before.git"
  cp -r "$D/before.git" "$D/after.git"
  cd "$D/after.git"; git update-ref -d $ALONE
  "$PYTHON" -m git_filter_repo --force --quiet --invert-paths --path-glob '*.log' --path-glob 'runs/*density-*.txt' > "$D/rewrite.txt" 2>&1
  git gc -q --prune=now
  # Every branch's files are what they were less those taken out.
  git -C "$D/before.git" for-each-ref --format='%(refname) %(objectname)' refs/heads | grep -v "^$ALONE " > "$D/were.txt"
  bad=0
  while read -r ref was; do
    a=$(git -C "$D/before.git" ls-tree -r "$was" | awk -F'\t' -v o="$OUT" '$2 !~ o' | sha1sum)
    b=$(git ls-tree -r "$ref" | sha1sum)
    [ "$a" = "$b" ] || { echo "NOT THE SAME: $ref"; bad=1; }
  done < "$D/were.txt"
  echo "$(wc -l < "$D/were.txt") branches; $(du -sh "$D/before.git" | cut -f1) before, $(du -sh . | cut -f1) after; $([ $bad = 0 ] && echo 'every file kept is as it was' || echo 'FAULTS, above')"
  [ $bad = 0 ] && touch "$D/checked"
  exit $bad
fi
[ -e "$D/checked" ] || { echo "not checked"; exit 1; }
cd "$D/after.git"
# Forty at a time, and none that has moved since the mirror was made.
xargs -L 40 < <(awk '{print $1":"$2}' "$D/were.txt") | while read -r some; do
  l=(); r=(); for x in $some; do l+=("--force-with-lease=$x"); r+=("+${x%%:*}:${x%%:*}"); done
  git push -q ${DRY:+--dry-run} "${l[@]}" "$URL" "${r[@]}" < /dev/null || echo "some of these did not go: $some"
done
echo "pushed${DRY:+ (not really)}"
