f=lambda k:seg[k]
L=len(FR[-1][1])
S_=[(.3,2.8,'100 rocks circle a young star.'),
(3.0,5.4,'Together they weigh 2.5 Earths.'),
(f(0)[0]+.2,f(0)[1]+.7,'Time jumps ahead until two of them meet.'),
(f(1)[0]+.4,f(1)[1]-.2,'A solid hit, 4.7 km a second.\nHours later they are one rock.'),
(f(3)[0]+.4,f(3)[1]-.2,'A faster one, 7.7 km a second.\nBoth are torn apart.'),
(f(5)[0]+.4,f(5)[1]-.2,'A near miss. Gravity pulls both out\nof shape, and they just brush past.'),
(f(7)[0]+.4,f(7)[1]-.2,'The biggest rock takes a direct hit.\nMost of the rock melts.'),
(end-3.9,end-.4,f'After {int(round(TT[-1],-4)):,} years: {L} rocks.\nThe biggest is almost a third of an Earth.')]
