#!/bin/bash
# The whole suite of the tree at $1, its logs in $2: three programs at once, the timing one by itself at the end.
cd "$1" || exit 1; O=$2; mkdir -p $O; export CARGO_INCREMENTAL=0 CARGO_PROFILE_TEST_DEBUG=0 CARGO_PROFILE_DEV_DEBUG=0
cargo test --no-run --message-format=json 2>$O/build.log | python3 -c "
import sys,json
for l in sys.stdin:
    try: m=json.loads(l)
    except: continue
    if m.get('executable') and m.get('profile',{}).get('test'): print(m['executable'])" | sort -u > $O/list
grep -q '^error' $O/build.log && { echo 'DID NOT BUILD'; grep -A9 '^error' $O/build.log | head -40; exit 1; }
date -u; wc -l < $O/list
grep -v '/budget-' $O/list | xargs -P 3 -I{} sh -c 'n=$(basename {}); {} > '$O'/$n.log 2>&1 || echo "exit $? $n"'
for b in $(grep '/budget-' $O/list); do $b > $O/$(basename $b).log 2>&1; done
cargo test --doc > $O/doc.log 2>&1; date -u
cat $O/*.log | grep -E '^test result' | awk '{p+=$4;f+=$6;i+=$8} END{print p" passed",f" failed",i" ignored"}'; grep -hE '^test .*FAILED' $O/*.log | grep -v result
