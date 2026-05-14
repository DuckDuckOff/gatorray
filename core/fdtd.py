"""FDTD wave propagation on the Gatorray."""

import numpy as np
import math

def run_fdtd(gatorray, source_func, src=None, rcv=None, n_steps=50000):
    """Generic FDTD: apply source_func at src, measure at rcv."""
    src = src if src is not None else gatorray.tc // 8
    rcv = rcv if rcv is not None else gatorray.tc - gatorray.tc // 8

    u = np.zeros(gatorray.tc)
    up = np.zeros(gatorray.tc)
    un = np.zeros(gatorray.tc)
    rx = np.zeros(n_steps)

    for n in range(n_steps):
        u[src] += source_func(n)
        un[1:-1] = (2 * u[1:-1] - up[1:-1] +
                    gatorray.cfl2 * gatorray.c2[1:-1] * (u[2:] + u[:-2] - 2 * u[1:-1]))
        for bc, dr in [(0, 1), (-1, -1)]:
            fac = (gatorray.CFL * gatorray.c[bc] - 1) / (gatorray.CFL * gatorray.c[bc] + 1)
            un[bc] = u[bc + dr] + fac * (un[bc + dr] - u[bc])
        rx[n] = u[rcv]
        up[:] = u
        u[:] = un

    return rx

def text_to_signal(text, dt, n_steps=50000):
    """Encode text bytes as a time-domain source signal."""
    b = text.encode('utf-8')
    s = np.zeros(n_steps)
    for i, by in enumerate(b):
        pos = int((i / len(b)) * n_steps) if len(b) > 0 else 0
        freq = 0.002 + (by / 255) * 0.248
        dur = max(1, n_steps // len(b) // 2) if len(b) > 0 else n_steps
        for j in range(dur):
            if pos + j < n_steps:
                s[pos + j] += math.sin(2 * math.pi * freq * (pos + j) * dt) * (0.1 + 0.9 * (by / 255))
    return s

def get_spectrum(gatorray, signal, n_steps=50000):
    """Run a signal through the Gatorray and return the spectrum."""
    rx = run_fdtd(gatorray, lambda n: signal[n] if n < n_steps else 0, n_steps=n_steps)
    freqs = np.fft.fftfreq(n_steps, gatorray.dt)[:n_steps // 2]
    spec = np.abs(np.fft.fft(rx))[:n_steps // 2]
    spec_s = np.abs(np.fft.fft(signal))[:n_steps // 2]
    trans = spec / (spec_s + 1e-10)
    return freqs, spec, trans

def get_impulse_response(gatorray, n_steps=50000):
    """Impulse at source -> full lattice fingerprint."""
    return get_spectrum(gatorray, np.array([1.0 if i == 0 else 0.0 for i in range(n_steps)]), n_steps)

def find_peaks(freqs, trans, fmin=0.001, fmax=0.25, min_ampl=0.05):
    """Manual peak detection in transfer function."""
    valid = (freqs > fmin) & (freqs < fmax)
    fv = freqs[valid]
    tv = trans[valid]
    peaks = []
    for i in range(2, len(tv) - 2):
        if (tv[i] > tv[i - 1] and tv[i] > tv[i - 2] and
            tv[i] > tv[i + 1] and tv[i] > tv[i + 2] and tv[i] > min_ampl):
            peaks.append({'f': fv[i], 'ampl': tv[i]})
    peaks.sort(key=lambda x: -x['ampl'])
    return peaks
