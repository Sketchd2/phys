# A rehearsal's save of December 2026 ("planet_disc 1", format 29) as this build reads it. What was added is given as "not used" or made anew:
# the long step is set a hair off, so that the program, asked for 4 days, works each rock's zones out again.
import struct,sys
d=open(sys.argv[1],'rb').read(); assert d[:6]==b'PHYS\x1d\0' and d[10:23]==b'planet_disc 1'
c,*m,heavy,steps,dt,before,ids,booked,met,fine=struct.unpack_from('<7dQQddQdQQ',d,23); i=23+120
n,=struct.unpack_from('<I',d,i); i+=4; assert n<1000
before+=steps*dt
out=b'PHYS'+struct.pack('<H',37)+d[6:22]+b'2'+struct.pack('<7dQQdIdQdQQdQI',c,*m,heavy,0,dt*(1+1e-9),30,before,ids,booked,met,fine,0.0,0,n)
for k in range(n): b=d[i:i+80]; out+=b+b[72:80]+struct.pack('<I',0); i+=80
q,=struct.unpack_from('<I',d,i); assert q<10**5
out+=d[i:i+4+32*q]; i+=4+32*q
made,=struct.unpack_from('<I',d,i); assert made==6
rest=d[i:]; assert len(rest)==4+48+24+24+32+24, len(rest)
print('bodies',n,'dt days',dt/86400,'made',struct.unpack_from('<6d',rest,4),'sizes',struct.unpack('<3Q',rest[-24:]))
open(sys.argv[2],'wb').write(out+rest[:-24]+bytes(24))
