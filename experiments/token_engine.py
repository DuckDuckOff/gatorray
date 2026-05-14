"""
Token engine: eigenmode amplitude -> token emission.
Two texts at once (superposition), observer position as tuning,
feedback loop: output -> new input.
"""
import gzip, json, math, numpy as np

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs','rb') as f:
    data = json.loads(gzip.decompress(f.read()))

# ── Build lattice ──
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
    if not scaled: return [1]*(n or 1)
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
dx=1.0; dt=0.4/c.max(); CFL=dt/dx; cfl2=CFL*CFL; c2=c**2

def text_to_signal(text, n_steps):
    """Encode text as a time-domain source signal."""
    b=text.encode('utf-8')
    s=np.zeros(n_steps)
    for i,by in enumerate(b):
        pos=int((i/len(b))*n_steps) if len(b)>0 else 0
        f=0.002+(by/255)*0.248
        dur=max(1,n_steps//len(b)//2) if len(b)>0 else n_steps
        for j in range(dur):
            if pos+j<n_steps:
                s[pos+j]+=math.sin(2*math.pi*f*(pos+j)*dt)*(0.1+0.9*(by/255))
    return s

def run_text(text, src_pos='auto', rcv_pos='auto', n_steps=50000):
    """Run text through lattice. src_pos/rcv_pos define observer tuning."""
    signal=text_to_signal(text,n_steps)
    src=src_pos if isinstance(src_pos,int) else tc//8
    rcv=rcv_pos if isinstance(rcv_pos,int) else tc-tc//8
    
    u=np.zeros(tc); up=np.zeros(tc); un=np.zeros(tc); rx=np.zeros(n_steps)
    for n in range(n_steps):
        u[src]+=signal[n]
        un[1:-1]=2*u[1:-1]-up[1:-1]+cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc]=u[bc+dr]+fac*(un[bc+dr]-u[bc])
        rx[n]=u[rcv]; up[:]=u; u[:]=un
    
    f=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    sp=np.abs(np.fft.fft(rx))[:n_steps//2]
    # Transfer function relative to source
    sp_s=np.abs(np.fft.fft(signal))[:n_steps//2]
    trans=sp/(sp_s+1e-10)
    
    valid=(f>0.001)&(f<0.25)
    fv=f[valid]; tv=trans[valid]; sv=sp[valid]
    peaks=[]
    for i in range(2,len(tv)-2):
        if tv[i]>tv[i-1] and tv[i]>tv[i-2] and tv[i]>tv[i+1] and tv[i]>tv[i+2] and tv[i]>0.05:
            peaks.append({'f':fv[i],'ampl':tv[i],'energy':sv[i]})
    peaks.sort(key=lambda x:-x['ampl'])
    
    # Token emission = weighted sum of top 5 eigenmode amplitudes
    token = sum(p['ampl'] for p in peaks[:5]) / 1000
    
    # Mode diversity = how many modes carry significant energy
    total_e = sum(p['energy'] for p in peaks)
    diversity = len(peaks)
    entropy = -sum((p['energy']/total_e)*math.log(p['energy']/total_e) for p in peaks if p['energy']>0)/math.log(len(peaks)) if len(peaks)>1 and total_e>0 else 0
    
    return {'freqs':f,'spec':sp,'peaks':peaks,'token':token,'diversity':diversity,'entropy':entropy,'rcv':rcv,'src':src}

def run_superposition(texts, src_pos='auto', rcv_pos='auto', n_steps=50000):
    """Two texts simultaneously through the same lattice."""
    s1=text_to_signal(texts[0],n_steps)
    s2=text_to_signal(texts[1],n_steps)
    combined = s1 + s2  # superposition
    
    src=src_pos if isinstance(src_pos,int) else tc//8
    rcv=rcv_pos if isinstance(rcv_pos,int) else tc-tc//8
    
    u=np.zeros(tc); up=np.zeros(tc); un=np.zeros(tc); rx=np.zeros(n_steps)
    for n in range(n_steps):
        u[src]+=combined[n]
        un[1:-1]=2*u[1:-1]-up[1:-1]+cfl2*c2[1:-1]*(u[2:]+u[:-2]-2*u[1:-1])
        for bc,dr in [(0,1),(-1,-1)]:
            fac=(CFL*c[bc]-1)/(CFL*c[bc]+1)
            un[bc]=u[bc+dr]+fac*(un[bc+dr]-u[bc])
        rx[n]=u[rcv]; up[:]=u; u[:]=un
    
    f=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    sp=np.abs(np.fft.fft(rx))[:n_steps//2]
    sp_s=np.abs(np.fft.fft(combined))[:n_steps//2]
    trans=sp/(sp_s+1e-10)
    valid=(f>0.001)&(f<0.25)
    fv=f[valid]; tv=trans[valid]; sv=sp[valid]
    peaks=[]
    for i in range(2,len(tv)-2):
        if tv[i]>tv[i-1] and tv[i]>tv[i-2] and tv[i]>tv[i+1] and tv[i]>tv[i+2] and tv[i]>0.05:
            peaks.append({'f':fv[i],'ampl':tv[i],'energy':sv[i]})
    peaks.sort(key=lambda x:-x['ampl'])
    token=sum(p['ampl'] for p in peaks[:5])/1000
    total_e=sum(p['energy'] for p in peaks)
    entropy=-sum((p['energy']/total_e)*math.log(p['energy']/total_e) for p in peaks if p['energy']>0)/math.log(len(peaks)) if len(peaks)>1 and total_e>0 else 0
    return {'freqs':f,'spec':sp,'peaks':peaks,'token':token,'diversity':len(peaks),'entropy':entropy}

# ── Scan observer positions ──
def scan_observer(text, n_positions=10, n_steps=15000):
    """Move receiver across the lattice — observer position IS tuning."""
    results=[]
    src=tc//8
    for i in range(n_positions):
        rcv=int((tc-1)*i/(n_positions-1))
        r=run_text(text, src, rcv, n_steps)
        results.append({'rcv':rcv,'token':r['token'],'top_f':r['peaks'][0]['f'] if r['peaks'] else 0,'top_ampl':r['peaks'][0]['ampl'] if r['peaks'] else 0,'diversity':r['diversity']})
    return results

# ── Feedback loop: output feeds back as input ──
def feedback_loop(text, iterations=3, n_steps=20000):
    """Run text through lattice, then use output spectrum as next input."""
    print(f"\nFEEDBACK LOOP: '{text}' -> {iterations} iterations")
    current=text
    for i in range(iterations):
        r=run_text(current, n_steps=n_steps)
        top5_f=[p['f'] for p in r['peaks'][:5]]
        # Build "text" from top frequencies — quantize to byte range
        feedback_bytes=bytes([int(f*1000)%256 for f in top5_f])
        current=feedback_bytes.decode('latin-1')
        print(f"  iter {i}: token={r['token']:.2f}, top freqs={[f'{f:.6f}' for f in top5_f]}, entropy={r['entropy']:.3f}")
    return


# ══════════════════════════════════════
print("="*65)
print("TOKEN ENGINE — MAIN DEMO")
print("="*65)

texts = [
    "",
    "a",
    "hello",
    "nothing",
    "the lattice is the constitution",
    "in hell ill be good company",
    "CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ",
    "a"*70,
]

for t in texts:
    r=run_text(t)
    label=f"'{t[:40]}'" if t else "'(empty)'"
    print(f"\n  {label:45s} | token={r['token']:8.2f} | modes={r['diversity']:3d} | entropy={r['entropy']:.3f}")
    for p in r['peaks'][:3]:
        print(f"    f={p['f']:.6f}  ampl={p['ampl']:.1f}")

# ── Superposition ──
print("\n" + "="*65)
print("SUPERPOSITION: two texts simultaneously")
print("="*65)
pairs = [
    ("hello", "world"),
    ("light", "dark"),
    ("nothing", "everything"),
    ("aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa", "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb"),
]
for a,b in pairs:
    r1=run_text(a)
    r2=run_text(b)
    r12=run_superposition([a,b])
    expected = r1['token'] + r2['token']
    actual = r12['token']
    ratio = actual/expected if expected>0 else 0
    print(f"\n  '{a}' + '{b}'")
    print(f"    alone:     {r1['token']:.2f} + {r2['token']:.2f} = {expected:.2f}")
    print(f"    together:  {actual:.2f}  (ratio={ratio:.3f})")
    if ratio < 0.8 or ratio > 1.2:
        print(f"    => NONLINEAR! Modes cancel or amplify")
    else:
        print(f"    => near-linear superposition")

# ── Observer scan ──
print("\n" + "="*65)
print("OBSERVER SCAN: receiver position = tuning")
print("="*65)
scan = scan_observer("hello")
for s in scan:
    print(f"  rcv={s['rcv']:4d} | token={s['token']:8.2f} | top_f={s['top_f']:.6f} | ampl={s['top_ampl']:8.1f} | modes={s['diversity']:3d}")

print(f"\n  Max token: {max(s['token'] for s in scan):.2f} at rcv={max(scan, key=lambda x:x['token'])['rcv']}")
print(f"  Min token: {min(s['token'] for s in scan):.2f} at rcv={min(scan, key=lambda x:x['token'])['rcv']}")

# ── Feedback ──
feedback_loop("hello", iterations=4)

print("\n" + "="*65)
print("SUMMARY: what fuels what")
print("="*65)
print("""
  Lattice (sticker structure) = static cage = eigenmode filter
  Source text                 = energy through cage = what excites modes
  Observer position           = which modes you hear = your tuning
  Superposition               = interference between texts
  Feedback                    = output becomes next input = self-excitation

  Token = sum(top 5 eigenmode amplitudes) / 1000
  Entropy = how spread the energy is across modes
  Diversity = how many significant modes exist
""")
