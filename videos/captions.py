"""Words on pictures, for every video alike: one look, wide or tall, at any size.

A video is a list of pictures and a list of captions, each `(from, to, words)` in seconds. `write` lays the words on and
hands the pictures straight to ffmpeg, so nothing is kept twice."""
import os, subprocess
from PIL import Image, ImageDraw, ImageFont

NAME = 'Re: Creation'  # the owner's title for the project, 31 December: regarding creation
# IBM Plex, the owner's choice of six: its serif tells the story, and its typewriter face says what was measured.
FONTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fonts', 'IBMPlex')


class Look:
    def __init__(self, w, h):
        self.w, self.h, self.tall = w, h, h > w
        self.u = (w / 360 if self.tall else h / 360)  # every size below is for a picture 360 on its short side
        self.big = ImageFont.truetype(FONTS + 'Serif-Bold.ttf', round(21 * self.u))
        self.huge = ImageFont.truetype(FONTS + 'Mono-Bold.ttf', round(27 * self.u))
        self.small = ImageFont.truetype(FONTS + 'Mono-Regular.ttf', round((10.5 if self.tall else 9.5) * self.u))

    def fit(self, words):
        """The lines as they were written if they fit, or else the same words over the fewest lines that do, as even as they go."""
        room = self.w - 28 * self.u
        size = self.big.getlength
        if all(size(line) <= room for line in words.split('\n')):
            return words
        every = words.split()
        for n in range(2, 6):
            for tight in range(40, 101):
                lines = ['']
                for w in every:
                    more = (lines[-1] + ' ' + w).strip()
                    if lines[-1] and size(more) > room * tight / 100:
                        lines.append(w)
                    else:
                        lines[-1] = more
                if len(lines) <= n and all(size(line) <= room for line in lines):
                    return '\n'.join(lines)
        raise SystemExit(f'does not fit {self.w} by {self.h}: {words!r}')

    def layer(self, words):
        """A caption, once. A phone puts its own words over the bottom fifth of a tall video, so ours stand above that."""
        o = Image.new('RGBA', (self.w, self.h))
        d = ImageDraw.Draw(o)
        words = self.fit(words)
        foot = self.h * (0.77 if self.tall else 0.945)
        d.multiline_text((self.w / 2, foot), words, font=self.big, fill='white', anchor='md', align='center',
                         spacing=5 * self.u, stroke_width=round(3 * self.u), stroke_fill=(0, 0, 0, 230))
        return o

    def number(self, im, n, of):
        """One big number at the top, and what it is of."""
        d = ImageDraw.Draw(im)
        x, y = (self.w / 2, self.h * 0.195) if self.tall else (self.w * 0.14, self.h * 0.3)
        d.text((x, y), n, font=self.huge, fill=(232, 237, 243), anchor='ms')
        d.text((x, y + 16 * self.u), of, font=self.small, fill=(176, 182, 193), anchor='ms')

    def corners(self, im, left, right):
        d = ImageDraw.Draw(im)
        grey, x = (176, 182, 193), 14 * self.u
        y = self.h * 0.09 if self.tall else 12 * self.u
        if self.tall:
            d.text((x, y), left, font=self.small, fill=grey)
            d.multiline_text((x, y + 17 * self.u), right, font=self.small, fill=grey, spacing=4 * self.u)
        else:
            d.text((x, y), left, font=self.small, fill=grey)
            d.multiline_text((self.w - x, y), right, font=self.small, fill=grey, anchor='ra', align='right', spacing=4 * self.u)


def write(out, look, fps, count, picture, captions, corner, number=None, crf=18, fade=0.5):
    """`picture(n)` gives picture n; `corner(n)` the words at its top left and right; `number(n)` a big number and what it is of, or None."""
    for (a, b, s), (c, _, _) in zip(captions, captions[1:]):
        assert a < b <= c + 1e-9, f'captions overlap at {s!r}'
    end = count / fps
    layers = [(a, b, look.layer(s)) for a, b, s in captions]
    p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{look.w}x{look.h}',
                          '-r', str(fps), '-i', '-', '-c:v', 'libx264', '-preset', 'medium', '-crf', str(crf),
                          '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out], stdin=subprocess.PIPE)
    for n in range(count):
        t = n / fps
        im = picture(n).convert('RGB')
        assert im.size == (look.w, look.h), im.size
        look.corners(im, *corner(n))
        if number and number(n):
            look.number(im, *number(n))
        for a, b, o in layers:
            if a <= t < b:
                q = min(1, (t - a) / .25 + 0.1, (b - t) / .25)
                im.paste(o.convert('RGB'), (0, 0), o.getchannel('A').point(lambda v: int(v * q)))
        if t > end - fade:
            im = Image.blend(im, Image.new('RGB', im.size), (t - end + fade) / fade)
        p.stdin.write(im.tobytes())
    p.stdin.close()
    if p.wait():
        raise SystemExit('ffmpeg failed')
    print(f'{out}: {end:.1f} s, {look.w} by {look.h}')
