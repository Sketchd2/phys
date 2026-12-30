# seg: fly, hit, fly, hit, fly, hit, fly, hit, fly
f=lambda k:seg[k]
S_=[(.3,2.8,'100 rocks circle a young star.'),
(3.0,5.4,'Together they weigh 2.5 Earths.'),
(f(0)[0]+.2,f(0)[1]+.7,'Time jumps ahead until two of them meet.'),
(f(1)[0]+.4,f(1)[1]-.2,'A slow hit, 3 km a second. They stick,\nand settle into one rock.'),
(f(3)[0]+.4,f(3)[1]-.2,'A glancing hit.\nThey scrape past and part.'),
(f(5)[0]+.4,f(5)[1]-.2,'A fast one, 12 km a second.\nBoth break apart.'),
(f(7)[0]+.4,f(7)[1]-.2,'The biggest hit of the run.\nAbout half of the rock melts.'),
(f(8)[0]+.3,f(8)[1]-.1,'The big ones sweep up the small ones.'),
(end-3.9,end-.4,'After 1.3 million years: 62 rocks.\nThe biggest is over half an Earth.')]
