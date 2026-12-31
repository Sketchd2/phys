# What coupled clusters change of what a group holds, among few empty orbitals (`LEAST`) and among all. `trim_check.py FULL FEW..`
import sys;from read import group,beyond
f=lambda p:(lambda e:(lambda b:b[3]-b[1])(beyond(e,max(e,key=len))))(group(p))
a=f(sys.argv[1]);print('%s all %+.4f'%('/'.join(sys.argv[1].split('/')[-2:]),a),*['%s %+.4f (%+.4f)'%(p.split('/')[-2].split('-')[-2:],f(p),f(p)-a) for p in sys.argv[2:]])
