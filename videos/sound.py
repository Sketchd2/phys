"""What the videos' sounds are made with: slow chords, bands of noise and a large room, from sine waves and noise alone."""
import wave

import numpy as np

RATE = 48000


class Sound:
    def __init__(self, seconds, seed):
        self.n = int(seconds * RATE)
        self.t = np.arange(self.n) / RATE
        self.end = self.n / RATE
        self.rng = np.random.default_rng(seed)

    def swell(self, a, b, up, down):
        return np.clip((self.t - a) / up, 0, 1) ** 1.5 * np.clip((b - self.t) / down, 0, 1) ** 1.5

    @staticmethod
    def band(x, low, high):
        f = np.fft.rfftfreq(len(x), 1 / RATE)
        return np.fft.irfft(np.fft.rfft(x) * (1 / (1 + (low / np.maximum(f, 1)) ** 4)) * (1 / (1 + (f / high) ** 4)), len(x))

    def note(self, hz, bright):
        """A slow, soft tone, a little out of tune with itself, in stereo."""
        ears = []
        for side in (-1, 1):
            x = 0
            for k in range(1, 7):
                for cents in (-4, 3):
                    f = hz * k * 2 ** ((cents + side * 1.5) / 1200)
                    x = x + np.sin(2 * np.pi * f * self.t + self.rng.uniform(0, 6.28)) * bright ** (k - 1) / k * (1 + .25 * np.sin(2 * np.pi * self.rng.uniform(.05, .15) * self.t + self.rng.uniform(0, 6.28)))
            ears.append(x)
        return np.array(ears)

    def chord(self, notes, a, b, up, down, loud, bright=.5):
        return sum(self.note(440 * 2 ** ((m - 69) / 12), bright) for m in notes) / len(notes) * self.swell(a, b, up, down) * loud

    def write(self, mix, out):
        """In a large room, faded at both ends, to a file."""
        m = int(3.2 * RATE)
        room = self.band(self.rng.normal(size=(2 * m)), 150, 4500).reshape(2, m) * np.exp(-np.arange(m) / RATE * 2.1)
        room /= np.sqrt((room ** 2).sum(1, keepdims=True))
        n, t, end = self.n, self.t, self.end
        size = n + m
        wet = np.fft.irfft(np.fft.rfft(mix, size) * np.fft.rfft(room, size), size)[:, :n]
        mix = mix * .7 + wet * .45
        mix *= np.clip(t / .15, 0, 1) * np.clip((end - t) / 1.2, 0, 1)
        mix = np.tanh(mix / np.abs(mix).max() * 1.4)
        with wave.open(out, 'wb') as w:
            w.setnchannels(2), w.setsampwidth(2), w.setframerate(RATE)
            w.writeframes((mix.T * .8 * 32767).astype('<i2').tobytes())
