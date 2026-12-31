"""The electrons' order of what a search found, meV an atom above the lowest: python3 ranks.py SOLVED.txt.."""
import re, sys
r = []
for f in sys.argv[1:]:
    for l in open(f):
        if l.startswith("cell"):
            n = int(re.search(r"atoms (\d+)", l)[1])
            r.append((float(re.findall(r"cold (-[\d.]+)", l)[-1]) / n, l.split()[1], n, "denser" in l.split("| atoms")[1], "settled true" in l, re.search(r"(\d+) s ", l)[1]))
for e, c, n, d, ok, s in sorted(r):
    print(f"{c} {(e - min(r)[0]) * 27211.386:8.1f}  {n} atoms  {'many waves' if d else 'few waves'}{'' if ok else '  NOT SETTLED'}  {s} s")
