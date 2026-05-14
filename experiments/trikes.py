"""
Eigentrike comparison: same Gatorray, different sources.
Also the Hadamard mapping: text bytes <-> trike frequencies.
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

def get_trike(text, n_steps=50000):
    """Return the eigentrike: 3 strongest modes at default position."""
    b=text.encode('utf-8')
    s=np.zeros(n_steps)
    for i,by in enumerate(b):
        pos=int((i/len(b))*n_steps) if len(b)>0 else 0
        f=0.002+(by/255)*0.248
        dur=max(1,n_steps//len(b)//2) if len(b)>0 else n_steps
        for j in range(dur):
            if pos+j<n_steps:
                s[pos+j]+=math.sin(2*math.pi*f*(pos+j)*dt)*(0.1+0.9*(by/255))
    src=tc//8; rcv=tc-tc//8
    u=np.zeros(tc); up=np.zeros(tc); un=np.zeros(tc); rx=np.zeros(n_steps)
    for n in range(n_steps):
        u[src]+=s[n]
        un[1:-1]=2*u[1:-1]-up[1:-1]+cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc]=u[bc+dr]+fac*(un[bc+dr]-u[bc])
        rx[n]=u[rcv]; up[:]=u; u[:]=un
    f=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    sp=np.abs(np.fft.fft(rx))[:n_steps//2]
    sp_s=np.abs(np.fft.fft(s))[:n_steps//2]
    trans=sp/(sp_s+1e-10)
    valid=(f>0.001)&(f<0.25)
    fv=f[valid]; tv=trans[valid]
    peaks=[]
    for i in range(2,len(tv)-2):
        if tv[i]>tv[i-1] and tv[i]>tv[i-2] and tv[i]>tv[i+1] and tv[i]>tv[i+2]:
            peaks.append({'f':fv[i],'ampl':tv[i]})
    peaks.sort(key=lambda x:-x['ampl'])
    trike=peaks[:3] if len(peaks)>=3 else peaks+[{'f':0,'ampl':0}]*(3-len(peaks))
    rest = peaks[3:7] if len(peaks)>=7 else peaks[3:]
    gap_to_4th = (trike[2]['ampl'] - rest[0]['ampl'])/trike[2]['ampl']*100 if len(rest)>0 and trike[2]['ampl']>0 else 0
    return trike, rest, gap_to_4th, len(peaks)

# ================================================================
# COMPARE: 8 texts on the same Gatorray
# ================================================================
print("=" * 70)
print("THE GATORRAY: same lattice, different trikes per source")
print("=" * 70)
print()
print(f"  Gatorray: {len(gap_seq)} layers, {tc} cells, {CELLS}x modulation")
print()

sources = [
    "a",
    "hello",
    "nothing",
    "in hell ill be good company",
    "the lattice is the constitution",
    "aaaa",
    "abab",
    "CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ",
]

print(f"  {'source':>45s} | {'trike (freq/ampl)':>55s} | {'4th gap':>7s} | {'total':>5s}")
dashline = "  " + "-" * 120
print(dashline)

for src in sources:
    trike, rest, gap, total_peaks = get_trike(src)
    parts = []
    for t in trike:
        parts.append(f"{t['f']:.4f}/{t['ampl']:.0f}")
    t_str = ", ".join(parts)
    safe = src[:40].encode('ascii','replace').decode('ascii')
    print(f"  {safe:>45s} | {t_str:>55s} | {gap:6.1f}% | {total_peaks:5d}")

# ================================================================
# HADAMARD RELATION: text bytes XOR -> trike frequency mapping
# ================================================================
print()
print("=" * 70)
print("HADAMARD MAPPING: text bytes <-> trike frequencies")
print("  (the 'second-first' reflection through the Gatorray)")
print("=" * 70)

for src in sources:
    if len(src) < 2: continue
    b = src.encode('utf-8')
    xor_gaps = [b[i] ^ b[i-1] for i in range(1, len(b))]
    trike, _, _, _ = get_trike(src)
    gap_sums = sum(xor_gaps)
    gap_mean = gap_sums / len(xor_gaps) if xor_gaps else 0
    double_xor = 0
    for i in range(1, len(xor_gaps)):
        double_xor ^= xor_gaps[i] ^ xor_gaps[i-1]
    safe = src[:40].encode('ascii','replace').decode('ascii')
    trike_f_str = ', '.join(f"{t['f']:.4f}" for t in trike)
    print(f"\n  '{safe}'")
    print(f"    xor gaps: {xor_gaps[:8]}{'...' if len(xor_gaps)>8 else ''}")
    print(f"    gap mean: {gap_mean:.1f}")
    print(f"    double-xor (H^2): {double_xor}")
    print(f"    trike: {trike_f_str}")

# ================================================================
# CYMATE PREVIEW: trike modes as standing wave profiles
# ================================================================
print()
print("=" * 70)
print("CYMATE PREVIEW: trike modes as standing wave profiles")
print("  (eventually: physical cymatic transducer arrays)")
print("=" * 70)

src = "in hell ill be good company"
trike, _, _, _ = get_trike(src, n_steps=50000)
safe = src.encode('ascii','replace').decode('ascii')
print(f"\n  Source: '{safe}'")
trike_f_str = ', '.join(f"{t['f']:.4f} Hz" for t in trike)
print(f"  Trike frequencies: {trike_f_str}")

for i, t in enumerate(trike):
    if t['f'] == 0:
        continue
    wavelength = 1.0 / (t['f'] * dx)
    half_waves = tc / wavelength if wavelength > 0 else 0
    antinode_positions = [j * wavelength/2 for j in range(int(tc/wavelength*2)+1) if j * wavelength/2 < tc]
    rcv_default = tc - tc//8
    antinodes_near_rcv = sum(1 for a in antinode_positions if abs(a - rcv_default) < wavelength/4)
    print(f"\n  Mode {i+1}: f={t['f']:.4f}, ampl={t['ampl']:.0f}")
    print(f"    wavelength: {wavelength:.1f} cells")
    print(f"    half-waves across lattice: {half_waves:.2f}")
    print(f"    antinodes near receiver: {antinodes_near_rcv}")
    if antinodes_near_rcv > 0:
        print(f"    => VISIBLE from default position")
    else:
        print(f"    => NODE at default position (invisible)")

print()
print("=" * 70)
print("STRUCTURE")
print("=" * 70)
print("""
  Gatorray    = the fixed lattice (gator geometry quantized)
  Source      = the text (variable, selects which modes excite)
  Trike       = the 3 strongest modes at receiver position
                = subjective persistent perception
  4th+ modes  = invisible from this position (node at receiver)
  
  The observer doesn't BECOME the modes.
  The observer IS at a position in the Gatorray.
  The eigentrike is what appears FROM that position.
  
  Different sources on the same Gatorray produce different trikes
  because the source determines the excitation pattern.
  The Gatorray is the filter; the source is what gets filtered.
""")
