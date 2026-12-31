#!/bin/sh
# One size of the tree video, from pictures to file. Wide and tall can be made side by side.
# PAGE is what `page.sh` makes.
#     videos/film.sh PAGE WORK OUT.mp4 WIDTH HEIGHT SCALE
set -e
cd "$(dirname "$0")"
rm -rf "$2"; node tree.js "$1" "$2" "$4" "$5" "$6"
python3 cut_tree.py "$2" "$3"
