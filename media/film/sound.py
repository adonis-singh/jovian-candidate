"""Original quiet instrumental bed and short, synchronized exposure clicks."""

import wave

import numpy as np
from scipy.signal import butter, fftconvolve, sosfilt

RATE = 48000


def mix(path, duration):
    rng = np.random.default_rng(1332631)
    music = np.zeros((round(RATE * duration), 2))

    def add(at, voice, pan):
        a = round(RATE * at)
        n = min(len(voice), len(music) - a)
        music[a : a + n] += voice[:n, None] * np.sqrt(
            [0.5 - 0.5 * pan, 0.5 + 0.5 * pan]
        )

    def note(at, key, gain, length, pan, soft=False):
        t = np.arange(int(length * RATE)) / RATE
        f = 440 * 2 ** ((key - 69) / 12)
        u = 2 * np.pi * f * t
        if soft:
            env = (
                (1 - np.exp(-2.2 * t))
                * np.exp(-0.32 * t)
                * np.minimum(1, (length - t) / 1.7)
            )
            voice = (
                np.sin(u)
                + np.sin(u * 1.003) * 0.72
                + 0.23 * np.sin(2 * u + 0.41 * np.sin(2 * t))
            ) * env
        else:
            env = (
                (1 - np.exp(-150 * t))
                * np.exp(-4.7 * t / length)
                * np.minimum(1, (length - t) / 0.12)
            )
            voice = np.sin(u + 0.46 * np.sin(2.001 * u) * np.exp(-4 * t))
            voice += 0.28 * np.sin(2.006 * u) * np.exp(-1.6 * t) + 0.09 * np.sin(
                3.018 * u
            ) * np.exp(-3.2 * t)
            voice *= env
        add(at, voice * gain, pan)

    # Quiet held fifths and major sevenths, with room for the archive cuts.
    for i, (root, high) in enumerate(
        [(38, 57), (35, 54), (31, 54), (33, 52), (38, 57), (35, 54), (31, 50), (38, 52)]
    ):
        start = i * 4.5
        for key, g, pan in [
            (root, 0.12, 0),
            (root + 12, 0.043, -0.27),
            (high, 0.034, 0.40),
        ]:
            note(start, key, g, 7.4, pan, True)
    for i, (at, key) in enumerate(
        [
            (0, 62),
            (0.75, 69),
            (2.25, 64),
            (3, 66),
            (4.5, 59),
            (5.25, 66),
            (6.75, 62),
            (7.5, 61),
            (9, 59),
            (10.5, 66),
            (12, 64),
            (13.5, 57),
            (15, 64),
            (15.75, 69),
            (17.25, 66),
            (18.5, 62),
            (19.75, 69),
            (21, 64),
            (22.5, 59),
            (24.25, 66),
            (26, 62),
            (27.75, 59),
            (29.5, 54),
            (30.5, 57),
            (31.5, 64),
            (33, 62),
        ]
    ):
        note(at, key, 0.083 if i % 2 else 0.114, 3.8, (-1) ** i * 0.26)
    for ch in range(2):
        t = np.arange(int(2.7 * RATE)) / RATE
        ir = rng.normal(size=len(t)) * np.exp(-2.5 * t) * np.minimum(1, t * 20)
        ir = sosfilt(
            butter(2, [150, 3800], btype="bandpass", fs=RATE, output="sos"), ir
        )
        ir = ir / np.linalg.norm(ir)
        music[:, ch] += 0.27 * fftconvolve(music[:, ch], ir)[: len(music)]
    for at in (
        [13.5, 14.75, 16]
        + [17.25 + 0.625 * i for i in range(7)]
        + [22.5 + 0.875 * i for i in range(4)]
        + [26 + 0.875 * i for i in range(4)]
    ):
        t = np.arange(3600) / RATE
        click = sosfilt(
            butter(2, [850, 5600], btype="bandpass", fs=RATE, output="sos"),
            rng.normal(size=len(t)),
        )
        add(
            at,
            0.078 * click * (np.exp(-225 * t) + 0.45 * np.exp(-290 * abs(t - 0.021))),
            0,
        )
    t = np.arange(len(music)) / RATE
    music *= np.clip((duration - t) / 1.65, 0, 1)[:, None] ** 2
    music *= np.minimum(1, t / 0.025)[:, None]
    with wave.open(str(path), "wb") as fp:
        fp.setnchannels(2)
        fp.setsampwidth(2)
        fp.setframerate(RATE)
        fp.writeframes(np.int16(14600 * music / np.max(np.abs(music))).tobytes())
