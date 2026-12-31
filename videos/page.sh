#!/bin/sh
# The page that is filmed: the engine with `bytes.patch`, which lets the film ask how much the tree is kept in, in the page's own frame.
#     videos/page.sh OUT.html        (in a checkout with the patch applied)
set -e
WASM="${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/phys.wasm"
cargo rustc --release --lib --target wasm32-unknown-unknown --crate-type cdylib
python3 -c "
import base64, sys
b = base64.b64encode(open(sys.argv[1], 'rb').read()).decode()
open(sys.argv[2], 'w').write(open('viewer/template.head.html').read() + open('viewer/template.tail.html').read().replace('__WASM_B64__', b))" "$WASM" "$1"
