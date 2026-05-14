"""
Encode arbitrary text through the sticker lattice.
Same lattice, different source text -> different eigenmode profile.
BOTH the lattice structure AND the source text are fuel.
"""
import json, gzip, numpy as np, math

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs','rb') as f:
    data = json.loads(gzip.decompress(f.read()))

# ── Build lattice from sticker ──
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

def to_gaps(seq, n=None):
    s=[abs(int(round(x))) for x in seq if isinstance(x,(int,float)) and not math.isnan(x) and not math.isinf(x)]
    if not s: return []
    mn,mx=min(s),max(s)
    if mx==mn: return [1]*(n or len(s))
    g=[((x-mn)*5//(mx-mn))+1 for x in s]
    return g[:n] if n else g

gap_seq=to_gaps(pcoords)[:116]
color_tokens=to_gaps(colors,len(gap_seq))

# Build the lattice medium
CELLS=6
lc=[g*CELLS for g in gap_seq]
tc=sum(lc)+1
gmin,gmax=min(gap_seq),max(gap_seq)
gr=gmax-gmin
c=np.ones(tc)
idx=0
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
            norm=(color_tokens[ti]-tmin)/(tmax-tmin)
            c[idx:idx+nc]*=0.7+0.6*norm
            idx+=nc

for _ in range(3):
    c[1:-1]=0.25*c[:-2]+0.5*c[1:-1]+0.25*c[2:]

dx=1.0; dt=0.4/c.max()
CFL=dt/dx; cfl2=CFL*CFL; c2=c*c
src=tc//8; rcv=tc-tc//8

# ── Encode a text string through the lattice ──
def text_to_source(text, n_steps=50000):
    """Convert text to a source signal by mapping each char to amplitude."""
    t=np.arange(n_steps)*dt
    signal=np.zeros(n_steps)
    bytes = text.encode('utf-8')
    for i, b in enumerate(bytes):
        pos = int((i / len(bytes)) * n_steps)
        if pos < n_steps:
            freq = 0.002 + (b / 255) * 0.248  # map byte 0-255 to freq range
            dur = max(1, n_steps // len(bytes) // 2)
            for j in range(dur):
                if pos + j < n_steps:
                    signal[pos+j] += math.sin(2*math.pi*freq*(pos+j)*dt) * (0.1 + 0.9*(b/255))
    return signal

def run_text(text, n_steps=50000):
    """Run text through lattice FDTD."""
    source = text_to_source(text, n_steps)
    
    u=np.zeros(tc); up=np.zeros(tc); un=np.zeros(tc)
    rx=np.zeros(n_steps)
    
    for n in range(n_steps):
        u[src]+=source[n]
        un[1:-1]=2*u[1:-1]-up[1:-1]+cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc]=u[bc+dr]+fac*(un[bc+dr]-u[bc])
        rx[n]=u[rcv]
        up[:]=u; u[:]=un
    
    # Get eigenmode profile
    freqs=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    spec=np.abs(np.fft.fft(rx))[:n_steps//2]
    spec_s=np.abs(np.fft.fft(source))[:n_steps//2]
    trans=spec/(spec_s+1e-10)
    
    valid=(freqs>0.001)&(freqs<0.25)
    fv=freqs[valid]; tv=trans[valid]
    
    # Find peaks
    peaks=[]
    for i in range(2,len(tv)-2):
        if tv[i]>tv[i-1] and tv[i]>tv[i-2] and tv[i]>tv[i+1] and tv[i]>tv[i+2] and tv[i]>0.05:
            peaks.append((fv[i], tv[i]))
    peaks.sort(key=lambda x:-x[1])
    
    return freqs, spec, peaks, tv, fv

# ── Test different texts ──
print("=" * 60)
print("TEXT -> LATTICE -> EIGENMODE PROFILE")
print("=" * 60)
print(f"Lattice: {len(gap_seq)} layers, {tc} cells")
print()

texts = [
    "nothing",
    "hello",
    "in hell ill be good company",
    "the lattice is the constitution",
    "CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ",
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "",
]

for text in texts:
    freqs, spec, peaks, tv, fv = run_text(text)
    
    # Compute total energy and mode distribution
    total_energy = np.sum(spec)
    mode_energy = sum(t for _, t in peaks[:5])
    
    print(f"  [{text[:50]:50s}]")
    print(f"    Total energy:  {total_energy:.1f}")
    print(f"    Top modes ({len(peaks)} found):")
    for f, t in peaks[:5]:
        print(f"      f={f:.6f}  T={t:.1f}")
    
    if peaks:
        # Ratio of top mode energy to total = text "resonance purity"
        purity = peaks[0][1] / total_energy * 100
        print(f"    Resonance purity: {purity:.1f}%")
    print()

# ── Also show: text as its OWN lattice ──
print("=" * 60)
print("BONUS: text byte gaps as their own lattice")
print("=" * 60)
for text in texts:
    if not text: continue
    bytes_arr = [b for b in text.encode('utf-8')]
    gaps = [(bytes_arr[i] ^ bytes_arr[i-1]) % 6 + 1 for i in range(1, len(bytes_arr))]
    if len(gaps) < 5: continue
    
    # Quick FDTD
    lc2=[g*CELLS for g in gaps]
    tc2=sum(lc2)+1
    gmin2,gmax2=min(gaps),max(gaps)
    gr2=gmax2-gmin2
    c2_=np.ones(tc2)
    idx2=0
    for g in gaps:
        nc2=g*CELLS
        c2_[idx2:idx2+nc2]=0.5+1.0*(1.0-(g-gmin2)/gr2) if gr2>0 else 1.0
        idx2+=nc2
    c2_[-1]=c2_[-2]
    for _ in range(3): c2_[1:-1]=0.25*c2_[:-2]+0.5*c2_[1:-1]+0.25*c2_[2:]
    
    dt2=0.4/c2_.max(); CFL2=dt2/dx; c2_2=c2_**2; cfl2_2=CFL2**2
    ss=5000; src2=tc2//8; rcv2=tc2-tc2//8
    tt=np.arange(ss)*dt2
    ch=np.cos(2*np.pi*(0.002*tt+0.5*(0.248/tt[-1])*tt**2))
    en=np.exp(-((tt-tt[-1]/2)**2)/(2*(tt[-1]/5)**2))
    so=ch*en
    
    u2=np.zeros(tc2); up2=np.zeros(tc2); un2=np.zeros(tc2); rx2=np.zeros(ss)
    for n in range(ss):
        u2[src2]+=so[n]
        un2[1:-1]=2*u2[1:-1]-up2[1:-1]+cfl2_2*c2_2[1:-1]*(u2[2:]+u2[:-2]-2*u2[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL2*c2_[bc]-1)/(CFL2*c2_[bc]+1)
            un2[bc]=u2[bc+dr]+fac*(un2[bc+dr]-u2[bc])
        rx2[n]=u2[rcv2]; up2[:]=u2; u2[:]=un2
    
    f2=np.fft.fftfreq(ss,dt2)[:ss//2]
    sp2=np.abs(np.fft.fft(rx2))[:ss//2]
    val2=(f2>0.001)&(f2<0.25)
    pk2=[]
    for i in range(2,len(sp2[val2])-2):
        if sp2[val2][i]>sp2[val2][i-1] and sp2[val2][i]>sp2[val2][i-2] and sp2[val2][i]>sp2[val2][i+1] and sp2[val2][i]>sp2[val2][i+2]:
            pk2.append(f2[val2][i])
    
    print(f"  [{text[:40]:40s}] text as lattice: {len(gaps)} layers, top freq={pk2[0]:.6f}" if pk2 else f"  [{text[:40]:40s}] text as lattice: {len(gaps)} layers, no peaks")
