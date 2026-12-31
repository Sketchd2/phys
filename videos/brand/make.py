"""Pictures for the channel: python3 make.py PLANET_PICTURES OUT_DIR. Every ball in them is a picture from the second try."""
import os
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

SEQ, OUT = sys.argv[1:3]
FONTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fonts')
serif = lambda n: ImageFont.truetype(f'{FONTS}/IBMPlexSerif-Bold.ttf', n)
mono = lambda n: ImageFont.truetype(f'{FONTS}/IBMPlexMono-Regular.ttf', n)
INK, WARM, DARK = (244, 238, 228), (240, 196, 132), (8, 8, 11)
names = sorted(os.listdir(SEQ))
at = lambda s: Image.open(f'{SEQ}/' + min(names, key=lambda n: abs(int(n.split('.')[0]) - s))).convert('RGB')


def ball(second, half, size):
    """The ball in the middle of a picture, half the crop's width around it, in points."""
    im = at(second)
    a = np.asarray(im.convert('L')).astype(float)
    ys, xs = np.nonzero(np.asarray(Image.fromarray(a.astype(np.uint8)).filter(ImageFilter.BoxBlur(9))) > 45)
    cx, cy = np.median(xs), np.median(ys)
    return im.crop((int(cx - half), int(cy - half), int(cx + half), int(cy + half))).resize((size, size), Image.LANCZOS)


def lighter(a, b):
    return Image.fromarray(np.maximum(np.asarray(a), np.asarray(b)))


def middle(im, text, font, fill, dy=0):
    d = ImageDraw.Draw(im)
    x0, y0, x1, y1 = d.textbbox((0, 0), text, font=font)
    d.text(((im.width - x0 - x1) / 2, (im.height - y0 - y1) / 2 + dy), text, font=font, fill=fill)


# 1: letters alone. 2: the ball alone. 3: "R e" with the ball and its reflection as the colon.
one = Image.new('RGB', (800, 800), DARK)
middle(one, 'Re:', serif(400), INK)
two = ball(14000, 118, 800)
three = Image.new('RGB', (800, 800), DARK)
d = ImageDraw.Draw(three)
f = serif(400)
w = d.textlength('Re', font=f)
x0, y0, x1, y1 = d.textbbox((0, 0), 'Re', font=f)
dot, gap = 122, 26
left = (800 - w - gap - dot) / 2
top = (800 - y0 - y1) / 2
d.text((left, top), 'Re', font=f, fill=INK)
e_top, base = d.textbbox((left, top), 'e', font=f)[1], d.textbbox((left, top), 'R', font=f)[3]
for y in (e_top - 8, base - dot + 4):
    b = ball(14000, 100, 146)
    p = Image.new('RGB', (800, 800))
    p.paste(b, (int(left + w + gap + dot / 2 - 73), int(y + dot / 2 - 73)))
    three = lighter(three, p)
for n, im in enumerate((one, two, three), 1):
    im.save(f'{OUT}/icon-{n}.png')

# The banner. A phone shows only the middle 1546 by 423 of it.
b = Image.new('RGB', (2560, 1440), (0, 0, 0))
im = at(9600)
im = im.resize((int(im.width * 1.5), int(im.height * 1.5)), Image.LANCZOS)
p = Image.new('RGB', b.size)
p.paste(im, (1830 - im.width // 2, 720 - im.height // 2))
b = lighter(b, p)
d = ImageDraw.Draw(b)
d.text((520, 592), 'Re: Creation', font=serif(132), fill=INK)
d.text((526, 775), 'Building a world from physical laws.', font=mono(38), fill=WARM)
d.text((526, 832), 'Wrong turns included.', font=mono(38), fill=WARM)
b.save(f'{OUT}/banner.png')

# One sheet to choose from: each as a circle, large and as small as in a comment, then the banner and its phone part.
s = Image.new('RGB', (1500, 1500), (32, 32, 36))
d = ImageDraw.Draw(s)
for i in (1, 2, 3):
    im = Image.open(f'{OUT}/icon-{i}.png')
    x = 60 + (i - 1) * 480
    for size, dx, dy in ((320, 0, 60), (72, 340, 308)):
        m = Image.new('L', (size * 4, size * 4))
        ImageDraw.Draw(m).ellipse((0, 0, size * 4 - 1, size * 4 - 1), fill=255)
        s.paste(im.resize((size, size), Image.LANCZOS), (x + dx, dy), m.resize((size, size), Image.LANCZOS))
    d.text((x, 395), f'{i}', font=serif(40), fill=INK)
d.text((60, 480), 'Banner on a television', font=mono(24), fill=INK)
s.paste(b.resize((880, 495), Image.LANCZOS), (60, 520))
d.text((60, 1045), 'Banner on a phone', font=mono(24), fill=INK)
s.paste(b.crop((507, 508, 2053, 931)).resize((1380, 378), Image.LANCZOS), (60, 1085))
s.save(f'{OUT}/sheet.png')
