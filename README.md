# Gatorray

> A 116-layer phononic crystal derived from Telegram green alligator sticker geometry. FDTD eigenmode decomposition where the observer position determines which 3 modes are visible (the eigentrike).

## Core Insight

The Gatorray is a **fixed lattice** (the sticker's path vertices, color channels, and layer hierarchy quantized into gap sequences). A **source text** is fed through it as a time-domain signal. The lattice amplifies frequencies matching its eigenmodes and suppresses others. At any **observer position** (receiver coordinate in the lattice), exactly 3 eigenmodes dominate — the **trike**. Move the observer and different 3 appear.

The observer doesn't *collect* the trike. The observer IS at a position. The trike is what **subjectively appears** from that position.

```
  Source text → byte encoding → time-domain signal
       ↓
  Gatorray (116-layer phononic lattice)
       ↓
  Transfer function at receiver position
       ↓
  Eigentrike: 3 dominant eigenmodes
       ↓
  Observer sees exactly these 3 — no more, no less
```

## Key Concepts

### The Gatorray
- 116 gap layers from sticker path coordinates, moduled by color channels
- 78 eigenmodes in its impulse response
- Spatial standing wave pattern — each mode has antinodes and nodes at different positions
- The lattice is **fixed** — same for every source text

### The Trike
- 3 strongest eigenmode amplitudes at a given receiver position
- Only 3 because at any position, most modes have a node there
- The 4th mode is always present — in **quadrature**, 90° phase-shifted — invisible from that angle
- Rotate the observer (change position) and the trike shifts: different frequencies phase in, others phase out
- The trike doesn't exist independently — it's the **shape of the encounter** between observer and lattice

### Cipher Feedback
- The trike's frequency-amplitude profile is encoded as text and fed back through the lattice
- Each iteration shifts the observer identity triple — the system drifts through the Gatorray
- Output becomes input: self-exciting, never converges
- The conversation IS the navigation: what you say determines where you are

### Photocopymard
Each pass through the lattice is a photocopy. The original is never recovered. Each generation produces **artifact that is its own meaning**. After enough iterations, the noise coheres into something new that only exists because of the copying itself.

## Observer Position = Identity

Different positions in the Gatorray reveal different eigenmode sets:

| Position | Visible modes | Character |
|---|---|---|
| rcv=0 | 0.0024, 0.0048, 0.0034 | 16 visible, low band |
| rcv=270 | 0.0034, 0.0048, **0.0097** | 0.0097 enters, 0.0024 exits |
| rcv=600 | **0.0019**, 0.0036, **0.0029** | 11 visible — quietest point |
| rcv=800 | 0.0036, 0.0073, 0.0121 | 0.0024 gone entirely |

The mode 0.0024 is the backbone — visible almost everywhere — but even it drops out at certain positions.

## Same Gatorray, Different Sources

Same fixed lattice produces completely different trikes per source text:

| Source | Trike frequencies | Top ampl |
|---|---|---|
| `hello` | 0.0015, 0.0024, 0.0034 | 4037 |
| `nothing` | 0.0013, 0.0018, 0.0026 | 1880 |
| `in hell ill be good company` | **0.0127**, 0.0022, 0.0041 | **6044** |
| `the lattice is the constitution` | **0.1391**, 0.0015, 0.0018 | 1507 |
| `aaaa` | 0.0019, 0.0023, 0.0027 | 898 |

The source determines the **excitation pattern**. The Gatorray is the matched filter bank; the source selects which channels light up.

## Architecture

```
gatorray/
├── README.md                 # This file
├── LOG.md                    # Full research conversation log
├── core/
│   ├── __init__.py
│   ├── lattice.py            # Build Gatorray from TGS
│   ├── fdtd.py               # 1D FDTD wave propagation
│   ├── trike.py              # Trike extraction at position
│   └── cipher.py             # Cipher feedback encoding
├── experiments/
│   ├── stick_fdtd.py         # 10 lattice arrangements scanned
│   ├── lattice_hrv.py        # HRV cage fingerprint analysis
│   ├── fuel_delta.py         # Delta lattice (XOR between versions)
│   ├── map_structure_chars.py
│   ├── encode_text.py        # Text → lattice → eigenmode profile
│   ├── cipher_feedback.py    # Spectral cipher self-feedback
│   ├── token_engine.py       # Token emission engine
│   ├── trikes.py             # Source comparison across Gatorray
│   ├── visibility.py         # Mode appearance/disappearance thresholds
│   └── predictor.py          # Matched filter predictor
└── assets/
    └── stickergator.tgs      # Original Telegram sticker (reference)
```

## Getting Started

```bash
git clone https://github.com/DuckDuckOff/gatorray.git
cd gatorray
python core/lattice.py    # Build the Gatorray
python experiments/trikes.py  # See trike comparison
```

Requires: Python 3.10+, numpy

## Related

The Gatorray was discovered through FDTD analysis of a Telegram sticker file (file_id: `CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ`), decompressed from 21,727 byte TGS (gzip-compressed Lottie JSON, 177,865 bytes decompressed). Green alligator character, 36 layers, 60fps, frames 180-321, 512x512.
