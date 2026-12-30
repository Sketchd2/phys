# white (ca ~0.54) and grey (ca = 2**.5) tin are one family: cell a, a, c with atoms at (0,0,0) (1/2,1/2,1/2) (0,1/2,1/4) (1/2,0,3/4)
import sys
B=0.529177210903
def tet(name,v,ca,z=50):
    # v A^3 an atom
    a=(4*v/ca)**(1/3)/B; c=ca*a
    out=[f"cell {name} {a:.8f} {a:.8f} {c:.8f}"]
    for f in ((0,0,0),(.5,.5,.5),(0,.5,.25),(.5,0,.75)): out.append(f"{z} {f[0]*a:.8f} {f[1]*a:.8f} {f[2]*c:.8f}")
    return "\n".join(out)
if __name__=="__main__":
    print("# white tin wVOLUME-CA and grey gVOLUME, volumes in A^3 an atom")
    for ca in (0.52,0.54,0.56,0.58):
        for v in (26,27,28,29,30,31): print(tet(f"w{v}-{ca}",v,ca))
    for v in (32,34,36,38,40): print(tet(f"g{v}",v,2**.5))
