"""Sound for the planet short: python3 sound_planet.py FILM.mp4 OUT.wav [--rocks]

None of it is the engine's. Space carries no sound, so this is music made here
from sine waves and noise, and the film's description says so. With --rocks it
also has a rumble and small ticks that follow how much the picture moves.
"""
import subprocess
import sys
import wave

import numpy as np

FILM, OUT = sys.argv[1:3]
ROCKS = '--rocks' in sys.argv
RATE, FPS, W, H = 48000, 24, 180, 145
rng = np.random.default_rng(13)

# The picture between the small print and the captions, small and grey.
raw = subprocess.run(['ffmpeg', '-v', 'error', '-i', FILM, '-vf', f'crop=720:580:0:260,scale={W}:{H},format=gray', '-f', 'rawvideo', '-'], capture_output=True, check=True).stdout
film = np.frombuffer(raw, np.uint8).reshape(-1, H, W).astype(float) / 255
moved = np.r_[0, np.abs(np.diff(film, axis=0)).mean((1, 2))]
n = int(len(film) / FPS * RATE)
t = np.arange(n) / RATE
print('seconds %.1f, largest changes at %s s' % (n / RATE, np.sort(np.argsort(moved)[-6:] / FPS).round(2)))

SWAP, SECOND, CRASH = 9.5, 13.0, 23.9


def over(values, smooth):
    k = np.hanning(int(smooth * FPS) | 1)
    values = np.convolve(np.pad(values, len(k) // 2, mode='edge'), k / k.sum(), 'valid')
    return np.interp(t, np.arange(len(film)) / FPS, values)


def swell(a, b, up, down):
    return np.clip((t - a) / up, 0, 1) ** 1.5 * np.clip((b - t) / down, 0, 1) ** 1.5


def band(x, low, high):
    f = np.fft.rfftfreq(len(x), 1 / RATE)
    return np.fft.irfft(np.fft.rfft(x) * (1 / (1 + (low / np.maximum(f, 1)) ** 4)) * (1 / (1 + (f / high) ** 4)), len(x))


def note(hz, bright):
    """A slow, soft tone, a little out of tune with itself, in stereo."""
    ears = []
    for side in (-1, 1):
        x = 0
        for k in range(1, 7):
            for cents in (-4, 3):
                f = hz * k * 2 ** ((cents + side * 1.5) / 1200)
                x = x + np.sin(2 * np.pi * f * t + rng.uniform(0, 6.28)) * bright ** (k - 1) / k * (1 + .25 * np.sin(2 * np.pi * rng.uniform(.05, .15) * t + rng.uniform(0, 6.28)))
        ears.append(x)
    return np.array(ears)


def chord(notes, a, b, up, down, loud, bright=.5):
    return sum(note(440 * 2 ** ((m - 69) / 12), bright) for m in notes) / len(notes) * swell(a, b, up, down) * loud


end = n / RATE
mix = chord([50, 57, 65, 69], 0, SWAP + 1.5, .8, 2.5, .5)                    # the first try: D minor, thin
mix += chord([53, 60, 67], SWAP, SECOND + 1.5, .05, 3.5, .45, .35)            # the swap, one plain step
mix += chord([46, 58, 62, 65], SECOND, CRASH + .8, 2.5, .9, .55)              # the second falls in
mix += chord([48, 60, 64, 67, 72], 18, CRASH + .4, 5.5, .5, .6, .6)           # and builds
mix += chord([38, 50, 57, 62, 66, 69], CRASH, 36, .06, 7, 1.0, .62)           # the crash, D major, wide
mix += chord([43, 55, 59, 62, 69], 31, 40.5, 3, 3.5, .55)                     # settling
mix += chord([38, 50, 57, 62, 66, 76], 37.5, end + .2, 2.5, 4, .6, .4)        # the end, left open

s = np.maximum(t - CRASH, 0)
hit = np.sin(2 * np.pi * (52 * s + 9 * (1 - np.exp(-s * 6)))) * np.exp(-s * 1.6) * (t > CRASH)
hit = hit + band(rng.normal(size=n), 90, 420) * np.exp(-s * 2.6) * (t > CRASH) * 1.4
mix += hit * (.9 if ROCKS else .45)

if ROCKS:
    # How much the picture moves, with the two cuts taken out of it.
    calm = moved.copy()
    for c in (SWAP, SECOND):
        i = int(c * FPS)
        calm[i - 4:i + 6] = np.median(calm[i - 20:i - 4])
    move = over(calm, .5)
    move = np.clip(move / np.percentile(move, 97), 0, 1)
    move[t > end - 2] *= np.clip((end - t[t > end - 2]) / 2, 0, 1)
    pushes = np.clip((t - 20) / 3, 0, 1)
    mix += band(rng.normal(size=n), 70, 260) * move * pushes * 1.1
    # Ticks only where rocks do hit each other, which is in the second try.
    ticks = np.zeros((2, n))
    for at in np.nonzero(rng.random(n) < 70 / RATE * (move * pushes) ** 1.3)[0]:
        m = min(int(.05 * RATE), n - at)
        u = np.arange(m) / RATE
        f, p = rng.uniform(500, 2600), rng.uniform(.2, .8)
        ticks[:, at:at + m] += np.sin(2 * np.pi * f * u) * np.exp(-u * rng.uniform(90, 220)) * rng.uniform(.05, 1) ** 2 * np.array([[p], [1 - p]])
    mix += ticks * .5

# A large room.
m = int(3.2 * RATE)
room = band(rng.normal(size=(2 * m)), 150, 4500).reshape(2, m) * np.exp(-np.arange(m) / RATE * 2.1)
room /= np.sqrt((room ** 2).sum(1, keepdims=True))
size = n + m
wet = np.fft.irfft(np.fft.rfft(mix, size) * np.fft.rfft(room, size), size)[:, :n]
mix = mix * .7 + wet * .45
mix *= np.clip(t / .15, 0, 1) * np.clip((end - t) / 1.2, 0, 1)
mix = np.tanh(mix / np.abs(mix).max() * 1.4)
with wave.open(OUT, 'wb') as w:
    w.setnchannels(2), w.setsampwidth(2), w.setframerate(RATE)
    w.writeframes((mix.T * .8 * 32767).astype('<i2').tobytes())
