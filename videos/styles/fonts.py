"""The same picture with its words in different fonts, to choose from.   python3 videos/styles/fonts.py PICTURE FONTDIR OUT.png"""
import sys
from PIL import Image, ImageDraw, ImageFont
pic, D, out = sys.argv[1:4]
I = '/usr/share/fonts/opentype/inter/Inter-SemiBold.otf'
P = [('Inter (now)', I, 42), ('National Park', D + '/NationalPark-Bold.ttf', 47), ('Young Serif', D + '/YoungSerif-Regular.ttf', 42),
     ('IBM Plex Serif', D + '/IBMPlexSerif-Bold.ttf', 41), ('Big Shoulders', D + '/BigShoulders-Bold.ttf', 58), ('IBM Plex Mono', D + '/IBMPlexMono-Bold.ttf', 34)]
W, H, G = 720, 1060, 16
sheet = Image.new('RGB', (3 * W + 2 * G, 2 * (H + 70) + G), 'white')
base = Image.open(pic).convert('RGB').resize((720, 1280), Image.LANCZOS)
for k, (name, path, size) in enumerate(P):
    im = base.copy(); d = ImageDraw.Draw(im)
    f = lambda s: ImageFont.truetype(path, round(s))
    d.text((28, 40), 'year 30 · 10.6 m tall\nRe: Creation', font=f(size * .57), fill=(176, 182, 193), spacing=8)
    d.text((360, 215), '843,200', font=f(size * 1.35), fill=(232, 237, 243), anchor='ms')
    d.text((360, 250), 'bytes held', font=f(size * .57), fill=(176, 182, 193), anchor='ms')
    words = 'Come back: the same tree,\nevery piece in its place.'
    assert max(f(size).getlength(l) for l in words.split('\n')) < 690, name
    d.multiline_text((360, 960), words, font=f(size), fill='white', anchor='md', align='center', spacing=10, stroke_width=5, stroke_fill=(0, 0, 0))
    x, y = k % 3 * (W + G), k // 3 * (H + 70 + G)
    ImageDraw.Draw(sheet).text((x + 10, y + 12), f'{k + 1}  {name}', font=ImageFont.truetype(I, 40), fill='black')
    sheet.paste(im.crop((0, 0, W, H)), (x, y + 70))
sheet.save(out)
