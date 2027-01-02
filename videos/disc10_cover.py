# The teaser's cover picture, cover.png, from the folder with the data.
import sys; sys.argv=['x','.','x']
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import disc10_teaser as t, skia
t.F.start(); s=skia.Surface(1080,1920); cv=s.getCanvas(); cv.clear(0xff000000)
t.F.put(cv,t.F.closeup('m4',.44,1080,1920,4.9),0,-160,1080,1920)
t.text(cv,'This is a',540,1440,112,'sb',mid=True,edge=16); t.text(cv,'near miss.',540,1565,112,'sb',mid=True,edge=16)
s.makeImageSnapshot().save('cover.png',skia.kPNG)
