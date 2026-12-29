"""Tables from logs/candidates-*.txt: what each treatment misses against the
spin-free Dirac equation, and what relativity is worth. Millihartree."""
import re, sys
def load(f):
    d = {}
    for line in open(f):
        m = re.match(r"(\w+)\s+(.*?)\s+E (-?[\d.]+) (.*)", line)
        if not m or "NOT" in line: continue
        t = m[4].split(); v = {"E": float(m[3])}
        i = 0
        while i < len(t):
            if i + 2 < len(t) and t[i+2] == "r":
                v[t[i]] = float(t[i+1]); v["r" + t[i]] = float(t[i+3]); i += 4
            else: v[t[i]] = float(t[i+1]); i += 2
        d.setdefault(m[1], {})[m[2]] = v
    return d
for f in sys.argv[1:]:
    d = load(f); print("\n#", f)
    for a, rows in d.items():
        keys = [k for k in rows["none"] if k != "E"]
        ref = rows["spin-free"]
        print(f"\n{a}   (radii in per cent, the rest mHa, less the spin-free value)\n| treatment | E | " + " | ".join(keys) + " |\n|" + "---|" * (len(keys) + 2))
        for t, v in rows.items():
            if t == "spin-free": continue
            c = [f"{100*(v[k]/ref[k]-1):+.3f}" if k[0] == "r" else f"{1000*(v[k]-ref[k]):+.3f}" for k in ["E"] + keys]
            print(f"| {t} | " + " | ".join(c) + " |")
