# The trial's ledger with the molecule's own bending and stretching in it (`lone_count.py`). **Made after the comparison**: a finding, not a
# blind answer. Nothing measured is used. `after.py water|ammonia`
import sys,io,contextlib,statistics as st
import choose,lone_count
name=sys.argv[1]
with contextlib.redirect_stdout(io.StringIO()):D,V,fore=choose.main(name);L=lone_count.main(name)
T,H,_=choose.OURS[name];s=H/T['df2'];new=[t+l/s for t,l in zip(fore,L)]
for what,r,f in(('groups',D,'%9.3f'),('its error',V,'%9.3f'),('the molecule itself',L,'%9.3f'),('together',[a+b for a,b in zip(D,L)],'%9.3f'),('foretold before',fore,'%9.1f'),('and now',new,'%9.1f')):print('%-20s'%what,''.join(f%x for x in r))
print('mean of all but the first: %.1f +- %.1f, was %.1f +- %.1f'%(st.mean(new[1:]),st.stdev(new[1:]),st.mean(fore[1:]),st.stdev(fore[1:])))
