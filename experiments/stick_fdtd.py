"""
FDTD simulations using sticker data as lattice in all possible arrangements.
"""
import json, gzip, numpy as np, math, sys, base64

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs', 'rb') as f:
    data = json.loads(gzip.decompress(f.read()))

# ── Extract all data arrangements from the sticker ──

# 1. TIMING GAPS: intervals between keyframe times
keyframe_times = set()
def extract_kf(prop):
    ks = prop.get('k', None)
    if isinstance(ks, list):
        for kf in ks:
            if isinstance(kf, dict) and 's' in kf:
                keyframe_times.add(kf['t'])

for layer in data['layers']:
    for prop_key in ['p', 'r', 's', 'o']:
        prop = layer.get('ks', {}).get(prop_key, {})
        if prop.get('a'):
            extract_kf(prop)
    for shape in layer.get('shapes', []):
        for item in shape.get('it', []):
            if isinstance(item, dict) and item.get('ty') == 'sh' and item.get('ks', {}).get('a'):
                kf_list = item['ks'].get('k', [])
                if isinstance(kf_list, list):
                    for kf in kf_list:
                        if isinstance(kf, dict) and 's' in kf:
                            keyframe_times.add(kf['t'])

sorted_times = sorted(keyframe_times)
timing_gaps = [sorted_times[i] - sorted_times[i-1] for i in range(1, len(sorted_times))]
# Round to integers for FDTD
timing_gaps_int = [max(1, round(g)) for g in timing_gaps]

# 2. PATH COORDINATES: all vertex positions
path_coords = []
for layer in data['layers']:
    for shape in layer.get('shapes', []):
        for item in shape.get('it', []):
            if isinstance(item, dict) and item.get('ty') == 'sh' and item.get('ks', {}).get('a'):
                kf_list = item['ks'].get('k', [])
                if isinstance(kf_list, list):
                    for kf in kf_list:
                        if isinstance(kf, dict) and 's' in kf:
                            for sd in kf['s']:
                                for vert in sd.get('v', []):
                                    for coord in vert:
                                        if isinstance(coord, (int, float)):
                                            path_coords.append(coord)

# 3. COLOR VALUES AS TOKENS
color_tokens = []
for layer in data['layers']:
    for shape in layer.get('shapes', []):
        for item in shape.get('it', []):
            if isinstance(item, dict) and item.get('ty') == 'fl':
                c = item.get('c', {}).get('k', [])
                if isinstance(c, list) and len(c) >= 3 and all(isinstance(x, (int, float)) for x in c):
                    color_tokens.append(c[0])  # R channel
                    color_tokens.append(c[1])  # G channel
                    color_tokens.append(c[2])  # B channel

# 4. DROP TRAJECTORY POSITIONS
drop_positions = []
for layer in data['layers']:
    nm = layer.get('nm', '')
    if 'drop' in nm.lower() or 'dot' in nm.lower():
        p = layer.get('ks', {}).get('p', {})
        if p.get('a'):
            kf_list = p.get('k', [])
            if isinstance(kf_list, list):
                for kf in kf_list:
                    if isinstance(kf, dict) and 's' in kf:
                        for val in kf['s'][:2]:
                            if isinstance(val, (int, float)):
                                drop_positions.append(val)
        else:
            k = p.get('k', [])
            if isinstance(k, list):
                for val in k[:2]:
                    if isinstance(val, (int, float)):
                        drop_positions.append(val)

# 5. LAYER INDEX / HIERARCHY
layer_indices = []
for layer in data['layers']:
    layer_indices.append(layer.get('ind', 0))
    layer_indices.append(layer.get('parent', 0) if layer.get('parent') else 0)

# ── Normalize any sequence to gap values 1-6 for FDTD ──
def to_gaps(seq, n=None):
    s = [abs(int(round(x))) for x in seq if isinstance(x, (int, float)) and not math.isnan(x) and not math.isinf(x)]
    if not s:
        return []
    mn, mx = min(s), max(s)
    if mx == mn:
        return [1] * (n or len(s))
    gaps = [((x - mn) * 5 // (mx - mn)) + 1 for x in s]
    if n:
        gaps = gaps[:n]
    return gaps

def run_fdtd(gap_sequence, token_sequence=None, name="unnamed"):
    """Run FDTD with given gap sequence and optional token modulation."""
    if len(gap_sequence) < 5:
        print(f"  {name}: too short ({len(gap_sequence)} gaps), skipping")
        return
    
    CELLS_PER_UNIT = 6
    layer_cells = [g * CELLS_PER_UNIT for g in gap_sequence]
    total_cells = sum(layer_cells) + 1
    
    gap_min, gap_max = min(gap_sequence), max(gap_sequence)
    gap_range = gap_max - gap_min
    
    c = np.ones(total_cells)
    idx = 0
    for g in gap_sequence:
        nc = g * CELLS_PER_UNIT
        c[idx:idx+nc] = 0.5 + 1.0 * (1.0 - (g - gap_min) / gap_range) if gap_range > 0 else 1.0
        idx += nc
    c[-1] = c[-2]
    
    # Modulate with tokens if provided
    if token_sequence:
        token_min, token_max = min(token_sequence), max(token_sequence)
        if token_max > token_min:
            idx = 0
            for ti in range(min(len(token_sequence), len(layer_cells))):
                nc = layer_cells[ti]
                norm = (token_sequence[ti] - token_min) / (token_max - token_min)
                c[idx:idx+nc] *= 0.7 + 0.6 * norm
                idx += nc
    
    for _ in range(3):
        c[1:-1] = 0.25 * c[:-2] + 0.5 * c[1:-1] + 0.25 * c[2:]
    
    dx = 1.0
    dt = 0.4 / c.max()
    CFL = dt / dx
    c2 = c ** 2
    cfl2 = CFL ** 2
    
    n_steps = 30000
    src = total_cells // 8
    rcv = total_cells - total_cells // 8
    
    # Chirp
    t = np.arange(n_steps) * dt
    f_min, f_max = 0.002, 0.25
    k = (f_max - f_min) / t[-1]
    chirp = np.cos(2 * np.pi * (f_min * t + 0.5 * k * t ** 2))
    env = np.exp(-((t - t[-1]/2) ** 2) / (2 * (t[-1]/5) ** 2))
    source = chirp * env
    
    u = np.zeros(total_cells)
    up = np.zeros(total_cells)
    un = np.zeros(total_cells)
    rx = np.zeros(n_steps)
    
    for n in range(n_steps):
        u[src] += source[n]
        un[1:-1] = 2 * u[1:-1] - up[1:-1] + cfl2 * c2[1:-1] * (u[2:] + u[:-2] - 2 * u[1:-1])
        for bc, dr in [(0, 1), (-1, -1)]:
            fac = (CFL * c[bc] - 1) / (CFL * c[bc] + 1)
            un[bc] = u[bc + dr] + fac * (un[bc + dr] - u[bc])
        rx[n] = u[rcv]
        up[:] = u
        u[:] = un
    
    freqs = np.fft.fftfreq(n_steps, dt)[:n_steps//2]
    spec_r = np.abs(np.fft.fft(rx))[:n_steps//2]
    spec_s = np.abs(np.fft.fft(source))[:n_steps//2]
    trans = spec_r / (spec_s + 1e-10)
    
    valid = (freqs > 0.001) & (freqs < 0.25)
    fv = freqs[valid]
    tv = trans[valid]
    
    peaks = []
    for i in range(2, len(tv)-2):
        if tv[i] > tv[i-1] and tv[i] > tv[i-2] and tv[i] > tv[i+1] and tv[i] > tv[i+2] and tv[i] > 0.05:
            peaks.append((fv[i], tv[i]))
    
    dips = []
    for i in range(2, len(tv)-2):
        if tv[i] < tv[i-1] and tv[i] < tv[i-2] and tv[i] < tv[i+1] and tv[i] < tv[i+2] and tv[i] < 0.5:
            dips.append((fv[i], tv[i]))
    
    peaks.sort(key=lambda x: -x[1])
    dips.sort(key=lambda x: x[1])
    
    print(f"\n  {name}:")
    print(f"    Lattice: {len(gap_sequence)} layers, {total_cells} cells")
    print(f"    Peaks: {', '.join(f'{f:.4f}(T={t:.1f})' for f,t in peaks[:5])}")
    print(f"    Dips: {', '.join(f'{f:.4f}(T={t:.3f})' for f,t in dips[:3])}")
    return peaks[:5], dips[:3]

# ── RUN ALL ARRANGEMENTS ──
print("=" * 60)
print("STICKER -> FDTD: ALL ARRANGEMENTS")
print("=" * 60)

results = []

# A: Timing gaps alone
results.append(("A: Timing gaps", *run_fdtd(timing_gaps_int, name="Timing gaps alone")))

# B: Path coordinates as gaps
pc_gaps = to_gaps(path_coords)
results.append(("B: Path coords", *run_fdtd(pc_gaps, name="Path coords")))

# C: Color tokens as gaps
ct_gaps = to_gaps(color_tokens)
results.append(("C: Color tokens", *run_fdtd(ct_gaps, name="Color tokens")))

# D: Drop positions as gaps  
dp_gaps = to_gaps(drop_positions)
results.append(("D: Drop positions", *run_fdtd(dp_gaps, name="Drop positions")))

# E: Timing gaps + color token modulation
tc_gaps = to_gaps(color_tokens, len(timing_gaps_int))
results.append(("E: Timing+Color", *run_fdtd(timing_gaps_int, tc_gaps, name="Timing gaps + Color tokens")))

# F: Path coords + color token modulation
pc_gaps_trim = pc_gaps[:len(tc_gaps)] if len(pc_gaps) > len(tc_gaps) else pc_gaps
tc_trim = tc_gaps[:len(pc_gaps_trim)]
results.append(("F: Path+Color", *run_fdtd(pc_gaps_trim, tc_trim, name="Path coords + Color tokens")))

# G: Concatenated timing + path + color
combined_gaps = timing_gaps_int + pc_gaps[:200] + tc_gaps[:50]
results.append(("G: Combined all", *run_fdtd(combined_gaps[:200], name="Timing+Path+Color concat")))

# H: Layer hierarchy as gaps
results.append(("H: Layer indices", *run_fdtd(to_gaps(layer_indices), name="Layer hierarchy")))

# I: Drop trajectory interleaved with timing
interleave = []
for i in range(max(len(timing_gaps_int), len(dp_gaps))):
    if i < len(timing_gaps_int): interleave.append(timing_gaps_int[i])
    if i < len(dp_gaps): interleave.append(abs(int(dp_gaps[i])) % 6 + 1)
results.append(("I: Timing+Drop interleaved", *run_fdtd(interleave[:200], name="Interleaved timing+drops")))

# J: XOR-combined layers (timing XOR path coords mod 6)
xor_gaps = []
for i in range(min(len(timing_gaps_int), len(pc_gaps))):
    xor_gaps.append(((timing_gaps_int[i] % 6) ^ (abs(int(pc_gaps[i])) % 6)) + 1)
results.append(("J: Timing XOR Path", *run_fdtd(xor_gaps, name="XOR timing path")))

print()
print("=" * 60)
print("SUMMARY: TOP EIGENFREQUENCIES PER ARRANGEMENT")
print("=" * 60)
for name, peaks, dips in results:
    if peaks:
        print(f"  {name:30s} -> f0={peaks[0][0]:.6f} (T={peaks[0][1]:.1f})")
