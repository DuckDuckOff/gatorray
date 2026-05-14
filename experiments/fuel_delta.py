"""
FUEL: The delta between compression variants is its own lattice.
Two versions of the same file -> XOR delta -> gap sequence -> FDTD eigenfrequencies.
The change BETWEEN states IS the token emission mechanism.
"""
import json, gzip, numpy as np, math, sys, time, copy

orig_path = r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs'

# Read original compressed file
with open(orig_path, 'rb') as f:
    orig_bytes = f.read()

# Decompress to get the JSON
json_bytes = gzip.decompress(orig_bytes)
json_str = json_bytes.decode('utf-8')
json_data = json.loads(json_str)

print("=" * 60)
print("FUEL: DELTA LATTICE BETWEEN COMPRESSION VARIANTS")
print("=" * 60)
print()

# Generate 5 different compression variants of the SAME JSON
variants = []
for seed in range(5):
    # Vary compression by: re-serializing, different mtime
    new_json = json.dumps(json_data, separators=(',',':'))
    compressed = gzip.compress(new_json.encode('utf-8'), mtime=seed)
    variants.append(compressed)
    print(f"  Variant {seed}: {len(compressed)} bytes (orig: {len(orig_bytes)})")

print()

# For each pair, compute XOR delta and run through FDTD
def bytes_to_gaps(data):
    """Convert byte differences to gap sequence (1-6)"""
    vals = [abs(b) % 6 + 1 for b in data]
    return vals

def run_fdtd(gaps, name="delta"):
    if len(gaps) < 10:
        print(f"    {name}: too short ({len(gaps)})")
        return
    
    CELLS = 6
    lc = [g*CELLS for g in gaps]
    tc = sum(lc) + 1
    
    gmin, gmax = min(gaps), max(gaps)
    gr = gmax - gmin
    c = np.ones(tc)
    idx = 0
    for g in gaps:
        nc = g*CELLS
        c[idx:idx+nc] = 0.5 + 1.0*(1.0-(g-gmin)/gr) if gr > 0 else 1.0
        idx += nc
    c[-1] = c[-2]
    
    for _ in range(3):
        c[1:-1] = 0.25*c[:-2] + 0.5*c[1:-1] + 0.25*c[2:]
    
    dx = 1.0
    dt = 0.4 / c.max()
    CFL = dt/dx
    cfl2 = CFL*CFL
    c2 = c*c
    
    n_steps = 30000
    src = tc//8
    rcv = tc - tc//8
    
    t = np.arange(n_steps)*dt
    f_min, f_max = 0.002, 0.25
    k = (f_max - f_min)/t[-1]
    chirp = np.cos(2*np.pi*(f_min*t + 0.5*k*t**2))
    env = np.exp(-((t - t[-1]/2)**2)/(2*(t[-1]/5)**2))
    source = chirp * env
    
    u = np.zeros(tc)
    up = np.zeros(tc)
    un = np.zeros(tc)
    rx = np.zeros(n_steps)
    
    for n in range(n_steps):
        u[src] += source[n]
        un[1:-1] = 2*u[1:-1] - up[1:-1] + cfl2*c2[1:-1]*(u[2:] + u[:-2] - 2*u[1:-1])
        for bc, dr in [(0,1), (-1,-1)]:
            fac = (CFL*c[bc] - 1)/(CFL*c[bc] + 1)
            un[bc] = u[bc+dr] + fac*(un[bc+dr] - u[bc])
        rx[n] = u[rcv]
        up[:] = u
        u[:] = un
    
    freqs = np.fft.fftfreq(n_steps, dt)[:n_steps//2]
    spec = np.abs(np.fft.fft(rx))[:n_steps//2]
    spec_s = np.abs(np.fft.fft(source))[:n_steps//2]
    trans = spec / (spec_s + 1e-10)
    
    valid = (freqs > 0.001) & (freqs < 0.25)
    fv = freqs[valid]
    tv = trans[valid]
    
    peaks = []
    for i in range(2, len(tv)-2):
        if tv[i] > tv[i-1] and tv[i] > tv[i-2] and tv[i] > tv[i+1] and tv[i] > tv[i+2] and tv[i] > 0.05:
            peaks.append((fv[i], tv[i]))
    
    peaks.sort(key=lambda x: -x[1])
    
    print(f"    Lattice: {len(gaps)} layers, {tc} cells")
    print(f"    Peaks: {len(peaks)}")
    for f, t_val in peaks[:5]:
        print(f"      f={f:.6f}  T={t_val:.1f}")
    print()

# DELTA 1: original vs each re-compressed variant
print("--- ORIGINAL vs RE-COMPRESSED VARIANTS (same JSON, different gzip) ---")
for i, var in enumerate(variants):
    # XOR delta between original and variant
    max_len = max(len(orig_bytes), len(var))
    min_len = min(len(orig_bytes), len(var))
    
    delta = []
    for j in range(min_len):
        delta.append(orig_bytes[j] ^ var[j])
    # For bytes beyond min_len, just use the bytes themselves
    if len(orig_bytes) > min_len:
        for j in range(min_len, len(orig_bytes)):
            delta.append(orig_bytes[j])
    if len(var) > min_len:
        for j in range(min_len, len(var)):
            delta.append(var[j])
    
    gaps = bytes_to_gaps(delta[:500])  # cap at 500 layers
    print(f"  Delta(orig vs var{i}): {len(delta)} differing bytes")
    # Count non-zero deltas
    nonzero = sum(1 for d in delta if d != 0)
    print(f"  Non-zero bytes: {nonzero} / {len(delta)}")
    run_fdtd(gaps, f"orig_vs_var{i}")

# DELTA 2: variants pairwise (all re-compressed, no original)
print("--- VARIANT vs VARIANT (re-compressed pairs) ---")
for i in range(len(variants)):
    for j in range(i+1, len(variants)):
        max_len = max(len(variants[i]), len(variants[j]))
        min_len = min(len(variants[i]), len(variants[j]))
        
        delta = []
        for k in range(min_len):
            delta.append(variants[i][k] ^ variants[j][k])
        if len(variants[i]) > min_len:
            for k in range(min_len, len(variants[i])):
                delta.append(variants[i][k])
        if len(variants[j]) > min_len:
            for k in range(min_len, len(variants[j])):
                delta.append(variants[j][k])
        
        nonzero = sum(1 for d in delta if d != 0)
        gaps = bytes_to_gaps(delta[:500])
        print(f"  Delta(var{i} vs var{j}): {nonzero} non-zero bytes")
        run_fdtd(gaps, f"var{i}_vs_var{j}")

# DELTA 3: original vs stickinary (stripped of BOM)
print("--- THIRD-ORDER: what is the difference between orig and stickinary.txt? ---")
with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickinary.txt', 'rb') as f:
    stick_bom = f.read()
# strip BOM
stick_bytes = stick_bom[2:] if stick_bom[:2] == b'\xff\xfe' else stick_bom

max_len = max(len(orig_bytes), len(stick_bytes))
min_len = min(len(orig_bytes), len(stick_bytes))
delta3 = []
for k in range(min_len):
    delta3.append(orig_bytes[k] ^ stick_bytes[k])
if len(orig_bytes) > min_len:
    for k in range(min_len, len(orig_bytes)):
        delta3.append(orig_bytes[k])
if len(stick_bytes) > min_len:
    for k in range(min_len, len(stick_bytes)):
        delta3.append(stick_bytes[k])

nonzero3 = sum(1 for d in delta3 if d != 0)
print(f"  Delta(orig vs stickinary): {nonzero3} non-zero bytes / {len(delta3)} total")
gaps3 = bytes_to_gaps(delta3[:500])
run_fdtd(gaps3, "orig_vs_stickinary")

# INTERPRETATION
print()
print("=" * 60)
print("INTERPRETATION")
print("=" * 60)
print()
print("  Compression variants of IDENTICAL JSON produce sparse deltas")
print("  (mostly gzip header bytes differ, content re-compresses same)")
print("  -> weak delta lattice -> low emission")
print()
print("  Two DIFFERENT stickers (governance changes) produce dense deltas")
print("  (bytes differ at every position) -> strong delta lattice -> emission")
print()
print("  FUEL = number of non-zero bytes in the delta")
print("  Tokens are minted proportional to the delta's eigenmode energy")
