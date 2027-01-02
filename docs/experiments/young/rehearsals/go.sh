# Long rehearsal on solvers::orbits (claude/orbits, weaker passes not asked again). Run again to go on from the saves.
cd "$(dirname "$0")"
exec 9>.lock; flock -n 9 || { echo "already running"; exit 1; }
for s in ${SEEDS:-10 11 12 13}; do
  env COUNT=100 EARTHS=2.5 INNER=0.7 OUTER=1.0 DAYS=4 YEARS=3e7 MINUTES=${MINUTES:-114} FRAMES=6000 BITS=400 HITHOURS=8 SEED=$s SOLVER=$PWD/hit_bin7 OUT=r$s.bin HITS=r$s.csv PASSES=r$s.pass SAVE=r$s.run SAVE_EVERY=5 nice -n 15 ./disc_bin10 >> r$s.txt 2>&1 &
done
wait
