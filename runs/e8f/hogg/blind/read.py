# What a group holds beyond its parts, kcal/mol: `read.py FILE..` -> hf, mp2, ccsd, ccsd(t) of two (or of three beyond its twos).
import sys,re
K=627.509474
def group(f):
    e={}
    for l in open(f):
        w=l.split()
        if w[0]=='part':
            assert w[3]=='true',f
            g=lambda k:float(w[w.index(k)+1])
            h=g('hf');v=[h,h+g('mp2')]
            if 'ccsd' in w: v+=[h+g('ccsd'),h+g('ccsd')+g('triples')]
            e[w[1]]=v
    return e
def beyond(e,which):
    # Inclusion and exclusion over every part.
    out=None
    import itertools
    for n in range(1,len(which)+1):
        for c in itertools.combinations(which,n):
            s=(-1)**(len(which)-n);v=e[''.join(c)]
            out=[s*x for x in v] if out is None else [a+s*x for a,x in zip(out,v)]
    return [x*K for x in out]
if __name__=='__main__':
    for f in sys.argv[1:]:
        e=group(f);w=max(e,key=len);print(f.split('/')[-2:],' '.join('%8.4f'%x for x in beyond(e,w)), open(f).readline().split()[-1],'functions')
