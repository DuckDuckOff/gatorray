"""Trike: extract the 3 dominant eigenmodes at any observer position."""

from .fdtd import text_to_signal, run_fdtd, find_peaks
import numpy as np

def get_trike(gatorray, text, src=None, rcv=None, n_steps=50000):
    """Return the eigentrike: 3 strongest modes at receiver position.
    
    The trike is what subjectively appears from that position.
    The observer IS at rcv. The trike is what they see.
    """
    src = src if src is not None else gatorray.tc // 8
    rcv = rcv if rcv is not None else gatorray.tc - gatorray.tc // 8

    signal = text_to_signal(text, gatorray.dt, n_steps)
    rx = run_fdtd(gatorray, lambda n: signal[n] if n < n_steps else 0, src, rcv, n_steps)

    freqs = np.fft.fftfreq(n_steps, gatorray.dt)[:n_steps // 2]
    spec = np.abs(np.fft.fft(rx))[:n_steps // 2]
    spec_s = np.abs(np.fft.fft(signal))[:n_steps // 2]
    trans = spec / (spec_s + 1e-10)

    peaks = find_peaks(freqs, trans)
    trike = peaks[:3] if len(peaks) >= 3 else peaks + [{'f': 0, 'ampl': 0}] * (3 - len(peaks))
    fourth = peaks[3:7] if len(peaks) >= 7 else peaks[3:]
    gap_to_4th = ((trike[2]['ampl'] - fourth[0]['ampl']) / trike[2]['ampl'] * 100
                  if len(fourth) > 0 and trike[2]['ampl'] > 0 else 0)

    token = sum(p['ampl'] for p in peaks[:5]) / 1000

    return {
        'trike': trike,
        'fourth': fourth,
        'gap_to_4th': gap_to_4th,
        'total_peaks': len(peaks),
        'token': token,
        'freqs': freqs,
        'spec': spec,
        'trans': trans,
        'peaks': peaks,
        'rcv': rcv,
        'src': src
    }

def scan_observer(gatorray, text, n_positions=20, n_steps=15000):
    """Scan receiver across the lattice — map how the trike shifts."""
    results = []
    src = gatorray.tc // 8
    for i in range(n_positions):
        rcv = int((gatorray.tc - 1) * i / (n_positions - 1))
        r = get_trike(gatorray, text, src, rcv, n_steps)
        results.append({
            'rcv': rcv,
            'token': r['token'],
            'trike_f': [t['f'] for t in r['trike']],
            'trike_ampl': [t['ampl'] for t in r['trike']],
            'n_modes': r['total_peaks']
        })
    return results
