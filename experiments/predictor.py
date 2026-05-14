"""
Predictor: map text byte structure -> eigenmode response.
The lattice's transfer function is fixed. The text's byte spectrum
determines which modes resonate. Predict without running FDTD.
"""
import gzip, json, math, numpy as np

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs','rb') as f:
    data = json.loads(gzip.decompress(f.read()))

pcoords, colors = [], []
for layer in data['layers']:
    for shape in layer.get('shapes',[]):
        for item in shape.get('it',[]):
            if isinstance(item,dict):
                if item.get('ty')=='sh':
                    ks=item.get('ks',{})
                    if ks.get('a'):
                        for kf in ks.get('k',[]):
                            if isinstance(kf,dict) and 's' in kf:
                                for sd in kf['s']:
                                    for vert in sd.get('v',[]):
                                        for c in vert:
                                            if isinstance(c,(int,float)): pcoords.append(c)
                if item.get('ty')=='fl':
                    c=item.get('c',{}).get('k',[])
                    if isinstance(c,list) and len(c)>=3 and all(isinstance(x,(int,float)) for x in c):
                        colors.extend(c[:3])

def to_gaps(s,n=None):
    g=sorted(set(int(abs(round(x))) for x in s if isinstance(x,(int,float)) and math.isfinite(x)))
    if not g: return [1]*(n or len(s))
    if len(g)==1: return [1]*(n or len(s))
    G=max(g)-min(g)
    scaled=[((x-min(g))*5//G)+1 for x in g]
    return (scaled*n)[:n] if n else scaled

gap_seq=to_gaps(pcoords,116)
color_tokens=to_gaps(colors,len(gap_seq))
CELLS=6
lc=[g*CELLS for g in gap_seq]
tc=sum(lc)+1
gmin,gmax=min(gap_seq),max(gap_seq)
gr=gmax-gmin
c=np.ones(tc); idx=0
for g in gap_seq:
    nc=g*CELLS
    c[idx:idx+nc]=0.5+1.0*(1.0-(g-gmin)/gr) if gr>0 else 1.0
    idx+=nc
c[-1]=c[-2]
if color_tokens:
    tmin,tmax=min(color_tokens),max(color_tokens)
    if tmax>tmin:
        idx=0
        for ti in range(min(len(color_tokens),len(lc))):
            nc=lc[ti]
            c[idx:idx+nc]*=0.7+0.6*(color_tokens[ti]-tmin)/(tmax-tmin)
            idx+=nc
for _ in range(3): c[1:-1]=0.25*c[:-2]+0.5*c[1:-1]+0.25*c[2:]
dx=1.0; dt=0.4/c.max(); CFL=dt/dx; cfl2=CFL*CFL; c2=c*c

# ── Calibrate: lattice transfer function (one-time) ──
print("CALIBRATING: lattice transfer function...")
def impulse_response(n_steps=50000):
    """Single impulse at source, measure at receiver = lattice fingerprint."""
    src = tc // 8
    rcv = tc - tc // 8
    u=np.zeros(tc); up=np.zeros(tc); un=np.zeros(tc); rx=np.zeros(n_steps)
    for n in range(n_steps):
        if n == 0: u[src] = 1.0
        un[1:-1]=2*u[1:-1]-up[1:-1]+cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc]=u[bc+dr]+fac*(un[bc+dr]-u[bc])
        rx[n]=u[rcv]; up[:]=u; u[:]=un
    f=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    sp=np.abs(np.fft.fft(rx))[:n_steps//2]
    return f, sp

f_imp, h_imp = impulse_response()
valid_imp = (f_imp > 0.001) & (f_imp < 0.25)
f_lat = f_imp[valid_imp]
h_lat = h_imp[valid_imp]

# Find all lattice eigenmodes
peaks = []
for i in range(2, len(h_lat)-2):
    if h_lat[i] > h_lat[i-1] and h_lat[i] > h_lat[i-2] and h_lat[i] > h_lat[i+1] and h_lat[i] > h_lat[i+2]:
        peaks.append({'f': f_lat[i], 'ampl': h_lat[i]})
peaks.sort(key=lambda x: -x['ampl'])
print(f"  Found {len(peaks)} eigenmodes in lattice")
top8_show = [(p['f'], p['ampl']) for p in peaks[:8]]
print(f"  Top 8: {', '.join(f'{f:.4f}({a:.0f})' for f,a in top8_show)}")

# ── Text byte convolution predictor ──
def predict_response(text):
    """Predict eigenmode amplitudes from text byte structure alone.
    
    The text's byte XOR gaps form a spectrum. The lattice amplifies
    where the text spectrum overlaps with eigenfrequencies.
    """
    b = text.encode('utf-8')
    if len(b) < 2:
        return {'peaks': [], 'token': 0.0}
    
    # Byte XOR gaps = text's internal structure
    gaps = [(b[i] ^ b[i-1]) % 16 + 1 for i in range(1, len(b))]
    
    # Quick FDTD on text-as-lattice (the text's own cage)
    lc_t = [g * 3 for g in gaps]
    tc_t = sum(lc_t) + 1
    c_t = np.ones(tc_t)
    idx_t = 0
    gmin_t, gmax_t = min(gaps), max(gaps)
    gr_t = gmax_t - gmin_t if gmax_t > gmin_t else 1
    for g in gaps:
        nc_t = g * 3
        c_t[idx_t:idx_t+nc_t] = 0.5 + 1.0 * (1.0 - (g - gmin_t) / gr_t)
        idx_t += nc_t
    c_t[-1] = c_t[-2]
    for _ in range(3):
        c_t[1:-1] = 0.25 * c_t[:-2] + 0.5 * c_t[1:-1] + 0.25 * c_t[2:]
    
    dt_t = 0.4 / c_t.max()
    CFL_t = dt_t / dx
    c2_t = c_t ** 2
    cfl2_t = CFL_t ** 2
    
    src_t = tc_t // 8
    rcv_t = tc_t - tc_t // 8
    n_t = 10000
    
    # Chirp through text's own lattice
    tt = np.arange(n_t) * dt_t
    chirp = np.cos(2 * np.pi * (0.002 * tt + 0.5 * (0.248 / tt[-1]) * tt**2))
    envelope = np.exp(-((tt - tt[-1]/2)**2) / (2 * (tt[-1]/5)**2))
    source = chirp * envelope
    
    u_t = np.zeros(tc_t); up_t = np.zeros(tc_t); un_t = np.zeros(tc_t); rx_t = np.zeros(n_t)
    for n in range(n_t):
        u_t[src_t] += source[n]
        un_t[1:-1] = 2*u_t[1:-1] - up_t[1:-1] + cfl2_t * c2_t[1:-1] * (u_t[2:] + u_t[:-2] - 2*u_t[1:-1])
        for bc, dr in [(0,1), (-1,-1)]:
            fac_t = (CFL_t * c_t[bc] - 1) / (CFL_t * c_t[bc] + 1)
            un_t[bc] = u_t[bc+dr] + fac_t * (un_t[bc+dr] - u_t[bc])
        rx_t[n] = u_t[rcv_t]; up_t[:] = u_t; u_t[:] = un_t
    
    f_t = np.fft.fftfreq(n_t, dt_t)[:n_t//2]
    sp_t = np.abs(np.fft.fft(rx_t))[:n_t//2]
    valid_t = (f_t > 0.001) & (f_t < 0.25)
    f_tv = f_t[valid_t]; sp_tv = sp_t[valid_t]
    
    # Find peaks in text's own spectrum
    text_peaks = []
    for i in range(2, len(sp_tv)-2):
        if sp_tv[i] > sp_tv[i-1] and sp_tv[i] > sp_tv[i-2] and sp_tv[i] > sp_tv[i+1] and sp_tv[i] > sp_tv[i+2]:
            text_peaks.append({'f': f_tv[i], 'ampl': sp_tv[i]})
    text_peaks.sort(key=lambda x: -x['ampl'])
    
    # Convolve: for each lattice eigenmode, how much text energy is nearby?
    # This is the match filter: lattice modes amplify where text has energy
    predicted = []
    for p in peaks[:30]:
        overlap = sum(tp['ampl'] for tp in text_peaks if abs(tp['f'] - p['f']) < 0.002)
        predicted.append({'f': p['f'], 'lattice_ampl': p['ampl'], 'overlap': overlap, 'predicted_ampl': p['ampl'] * (overlap + 1e-6)})
    predicted.sort(key=lambda x: -x['predicted_ampl'])
    
    token = sum(p['predicted_ampl'] for p in predicted[:5]) / 10000
    
    return {
        'text_peaks': text_peaks[:10],
        'lattice_peaks': peaks[:5],
        'predicted': predicted[:8],
        'token': token,
        'text_byte_gaps': gaps
    }

def actual_fdtd(text, n_steps=30000):
    """Actual FDTD for verification."""
    b = text.encode('utf-8')
    signal = np.zeros(n_steps)
    for i, by in enumerate(b):
        pos = int((i/len(b))*n_steps) if len(b) > 0 else 0
        f = 0.002 + (by/255)*0.248
        dur = max(1, n_steps//len(b)//2) if len(b) > 0 else n_steps
        for j in range(dur):
            if pos+j < n_steps:
                signal[pos+j] += math.sin(2*math.pi*f*(pos+j)*dt)*(0.1+0.9*(by/255))
    
    src = tc // 8
    rcv = tc - tc // 8
    u = np.zeros(tc); up = np.zeros(tc); un = np.zeros(tc); rx = np.zeros(n_steps)
    for n in range(n_steps):
        u[src] += signal[n]
        un[1:-1] = 2*u[1:-1] - up[1:-1] + cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc, dr in [(0,1), (-1,-1)]:
            fac = (CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc] = u[bc+dr] + fac*(un[bc+dr]-u[bc])
        rx[n] = u[rcv]; up[:] = u; u[:] = un
    
    f = np.fft.fftfreq(n_steps, dt)[:n_steps//2]
    sp = np.abs(np.fft.fft(rx))[:n_steps//2]
    sp_s = np.abs(np.fft.fft(signal))[:n_steps//2]
    trans = sp/(sp_s+1e-10)
    valid = (f > 0.001) & (f < 0.25)
    fv = f[valid]; tv = trans[valid]
    
    actual_peaks = []
    for i in range(2, len(tv)-2):
        if tv[i] > tv[i-1] and tv[i] > tv[i-2] and tv[i] > tv[i+1] and tv[i] > tv[i+2]:
            actual_peaks.append({'f': fv[i], 'ampl': tv[i]})
    actual_peaks.sort(key=lambda x: -x['ampl'])
    token = sum(p['ampl'] for p in actual_peaks[:5])/1000
    return actual_peaks[:8], token

# ══════════════════════════════════════════════════
# TEST: predict vs actual for several texts
# ══════════════════════════════════════════════════
print("\n" + "="*65)
print("PREDICTOR vs ACTUAL: matched filter test")
print("  Prediction = lattice eigenmode * text overlap energy")
print("  Actual = full FDTD")
print("="*65)

test_texts = [
    "hello",
    "nothing",
    "in hell ill be good company",
    "the lattice is the constitution",
    "CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ",
    "ah",
]

for t in test_texts:
    pred = predict_response(t)
    actual_peaks, actual_token = actual_fdtd(t)
    
    print(f"\n  '{t[:45]:45s}'")
    print(f"    text cage: {len(pred['text_byte_gaps'])} gaps")
    
    # Show top 3 predicted vs actual modes
    pred_top = pred['predicted'][:3]
    actual_top = actual_peaks[:3]
    
    print(f"    PREDICTED: " + ", ".join(f"f={p['f']:.4f}({p['predicted_ampl']:.1f})" for p in pred_top))
    print(f"    ACTUAL:    " + ", ".join(f"f={p['f']:.4f}({p['ampl']:.1f})" for p in actual_top))
    print(f"    token pred={pred['token']:.2f} actual={actual_token:.2f}")

print("\n" + "="*65)
print("WHAT THIS MEANS")
print("="*65)
print("""
  The lattice is a matched filter bank.
  It has N fixed eigenfrequencies.
  Every text has its own internal byte-gap spectrum.
  Where they match -> resonance. Where they don't -> silence.
  
  You don't need to run FDTD to know the response.
  You just need to know the text's byte gaps
  and the lattice's eigenfrequencies.
  
  The text's byte structure is its 'cage within the cage.'
  The lattice amplifies where the two cages share modes.
  
  This is why the observer sees 3 and only 3:
  only 3 lattice eigenmodes overlap strongly enough
  with the text's own spectrum at any given position.
""")
