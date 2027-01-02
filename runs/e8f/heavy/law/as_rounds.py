"""Cells solved by metal_cell, laid out as examples/crystal_rounds.rs keeps its own, so that it takes the work on from there:
python3 as_rounds.py OUT LONE CELLS.txt.. -- SOLVED.txt..   (LONE: the cell that is one atom by itself; one element)
Copper's: python3 as_rounds.py OUT a71 cu-1.txt cu-2.txt cu-3.txt cu-4.txt -- solved/*.txt
Tin's:    python3 as_rounds.py OUT f45 sn-1.txt sn-2.txt sn-3.txt -- solved-sn/*.txt"""
import os, sys
def blocks(files):
    o, k = {}, None
    for f in files:
        for l in open(f):
            l = l.rstrip("\n")
            if l.startswith("cell "):
                k = l.split()[1]; o.setdefault(k, []).append([l])
            elif l.startswith("#"): k = None
            elif k and l.strip(): o[k][-1].append(l)
    return o
if __name__ == "__main__":
    out, lone, rest = sys.argv[1], sys.argv[2], sys.argv[3:]
    cells, answers = blocks(rest[:rest.index("--")]), blocks(rest[rest.index("--") + 1:])
    os.makedirs(out, exist_ok=True)
    names = [lone] + [n for n in cells if n in answers and n != lone]
    c, s = ["# by as_rounds.py"], []
    for i, n in enumerate(names):
        to = "a000" if n == lone else f"x{i - 1:03d}"
        c += ["# round 0 " + ("alone" if n == lone else "formula 0 a start; was " + n)] + [l.replace("cell " + n, "cell " + to, 1) for l in cells[n][0]]
        s += [l.replace("cell " + n, "cell " + to, 1) for a in answers[n] for l in a]
    open(out + "/cells.txt", "w").write("\n".join(c) + "\n"); open(out + "/solved.txt", "w").write("\n".join(s) + "\n")
    print(len(names), "cells; without an answer:", " ".join(n for n in cells if n not in answers))
