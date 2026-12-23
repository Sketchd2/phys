for T in 300 400; do ../venv/bin/python md.py d8.npz,800,lr,600 $T 2 120 > md-800-$T.log 2>&1 & done; wait
