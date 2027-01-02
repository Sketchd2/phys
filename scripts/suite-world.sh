#!/bin/bash
# Every test that uses the world, of the tree at $1, logs in $2: some nine minutes, for a change that the electrons and the learned law never see.
cd "$1" || exit 1; O=$2; rm -rf "$O"; mkdir -p $O; export CARGO_INCREMENTAL=0 CARGO_PROFILE_TEST_DEBUG=0 CARGO_PROFILE_DEV_DEBUG=0
T=$(grep -l "World\|tree::Tree\|morph::" tests/*.rs | xargs -n1 basename | sed 's/\.rs//' | grep -v "zz_\|postgres")
cargo test --lib $(for t in $T; do echo --test $t; done) --no-run --message-format=json 2>$O/build.log | python3 -c "
import sys,json
for l in sys.stdin:
    try: m=json.loads(l)
    except: continue
    if m.get('executable') and m.get('profile',{}).get('test'): print(m['executable'])" | sort -u > $O/list
grep -q '^error' $O/build.log && { echo 'DID NOT BUILD'; exit 1; }
xargs -a $O/list -P 4 -I{} sh -c 'n=$(basename {}); {} > '$O'/$n.log 2>&1 || echo "exit $? $n"'
cat $O/*.log | grep -E '^test result' | awk '{p+=$4;f+=$6} END{print p" passed",f" failed"}'; grep -hE '^test .*FAILED' $O/*.log | grep -v result
