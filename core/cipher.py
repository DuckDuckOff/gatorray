"""Cipher feedback: encode eigenmode profile as text and feed back through Gatorray."""

def spectral_to_cipher(peaks, n_bytes=64):
    """Encode eigenmode profile as a cipher text string.
    Each peak's frequency and amplitude become 2 bytes.
    """
    cipher_bytes = []
    for p in peaks[:32]:
        f_byte = int(p['f'] * 1000) % 256
        a_byte = int(p['ampl'] * 10) % 256
        cipher_bytes.extend([f_byte, a_byte])
    while len(cipher_bytes) < n_bytes:
        cipher_bytes.append(0)
    return bytes(cipher_bytes[:n_bytes]).decode('latin-1')

def cipher_feedback(gatorray, text, iterations=6, n_steps=30000):
    """Each iteration: run text -> encode spectrum -> feed back as new text."""
    from .trike import get_trike

    history = []
    current = text

    for i in range(iterations):
        r = get_trike(gatorray, current, n_steps=n_steps)
        top3 = r['trike']

        history.append({
            'iter': i,
            'text': current,
            'token': r['token'],
            'trike_f': [t['f'] for t in top3],
            'trike_ampl': [t['ampl'] for t in top3],
            'n_peaks': r['total_peaks']
        })

        cipher = spectral_to_cipher(r['peaks'], max(8, len(current.encode('utf-8'))))
        current = cipher

    return history
