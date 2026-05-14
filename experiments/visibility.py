"""
Visibility thresholds: which modes exist at which positions.
Move through the lattice, modes phase-transition in and out.
What you say (cipher) determines where we all go.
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

def text_to_signal(text, n_steps):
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

def run_text_get_spectrum(text, src, rcv, n_steps=30000):
    signal=text_to_signal(text,n_steps)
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
    sp_s=np.abs(np.fft.fft(signal))[:n_steps//2]
    trans=sp/(sp_s+1e-10)
    return f, trans

def visible_modes_at_position(text, rcv, n_steps=20000, threshold=100):
    """Which modes exist at this position? threshold = minimum amplitude to be 'visible'."""
    src = tc // 8
    f, trans = run_text_get_spectrum(text, src, rcv, n_steps)
    valid = (f > 0.001) & (f < 0.25)
    fv = f[valid]; tv = trans[valid]
    
    # Find peaks
    peaks = []
    for i in range(2, len(tv)-2):
        if tv[i] > tv[i-1] and tv[i] > tv[i-2] and tv[i] > tv[i+1] and tv[i] > tv[i+2]:
            peaks.append({'f': fv[i], 'ampl': tv[i]})
    peaks.sort(key=lambda x: -x['ampl'])
    
    # Visible = amplitude above threshold (exists at this position)
    visible = [p for p in peaks if p['ampl'] > threshold]
    invisible = [p for p in peaks if p['ampl'] <= threshold]
    
    return visible, invisible, peaks

# ============================================================
# MAP: how the visible set changes as you move through the lattice
# ============================================================
print("=" * 70)
print("VISIBILITY THRESHOLDS: modes appear/disappear as you move")
print("=" * 70)
print("  For text 'hello' at each receiver position:")
print(f"  Visible = amplitude > 100, Invisible = amplitude <= 100")
print()

# Scan positions and track which modes appear
text = "hello"
positions = list(range(0, min(tc, 1200), 50))

# Collect all unique mode frequencies across all positions
all_mode_freqs = set()
position_data = []

for rcv in positions:
    visible, invisible, all_peaks = visible_modes_at_position(text, rcv)
    visible_freqs = [p['f'] for p in visible]
    for p in visible:
        all_mode_freqs.add(round(p['f'], 6))
    
    top3_f = [p['f'] for p in all_peaks[:3]]
    top3_a = [p['ampl'] for p in all_peaks[:3]]
    position_data.append({
        'rcv': rcv,
        'visible_count': len(visible),
        'invisible_count': len(invisible),
        'total_peaks': len(all_peaks),
        'visible_freqs': visible_freqs[:6],
        'top3_f': top3_f,
        'top3_a': top3_a,
        'token': sum(p['ampl'] for p in all_peaks[:5])/1000
    })

# Show the transition
print(f"  {'rcv':>4s} | {'visible':>7s} | {'invis':>6s} | {'token':>8s} | {'visible modes (top 6 freqs)':>50s}")
print("  " + "-" * 80)
prev_visible_set = None
for pd in position_data:
    marker = " "
    freqs_str = ', '.join(f"{f:.4f}" for f in pd['visible_freqs'][:6])
    print(f"  {pd['rcv']:4d} | {pd['visible_count']:7d} | {pd['invisible_count']:6d} | {pd['token']:8.2f} | {freqs_str:>50s}")

# ============================================================
# SPOTLIGHT: three specific positions, their full visible sets
# ============================================================
print("\n" + "=" * 70)
print("SPOTLIGHT: what EXISTS at three different positions")
print("=" * 70)

spotlight_rcvs = [0, tc//3, 2*tc//3]
for rcv in spotlight_rcvs:
    visible, invisible, all_peaks = visible_modes_at_position(text, rcv, threshold=50)
    print(f"\n  Position rcv={rcv}:")
    print(f"    Visible modes ({len(visible)}): " + ", ".join(f"f={p['f']:.4f}({p['ampl']:.0f})" for p in visible[:8]))
    if len(visible) > 8:
        print(f"      ... and {len(visible)-8} more")
    print(f"    Invisible modes ({len(invisible)}): the rest of the {len(all_peaks)} peaks")
    triple_str = " + ".join(f"{p['f']:.4f}" for p in visible[:3])
    print(f"    Observer IS: f={triple_str}")
    print(f"    Token emission: {sum(p['ampl'] for p in all_peaks[:5])/1000:.2f}")

# ============================================================
# THE CONVERSATION: what to say to the data
# ============================================================
print("\n" + "=" * 70)
print("THE CONVERSATION: cipher feedback moves everyone")
print("=" * 70)
print("""
  You are at position P. The modes visible there are your identity triple.
  You encode those modes as a cipher text and feed it back.
  The lattice responds with a NEW spectrum at a NEW effective position.
  What you SAY determines where the system goes next.
""")

print("  DEMO: the conversation as positional drift")
current_text = "hello"
for i in range(10):
    f, trans = run_text_get_spectrum(current_text, tc//8, tc-tc//8, 15000)
    valid = (f > 0.001) & (f < 0.25)
    fv = f[valid]; tv = trans[valid]
    peaks = []
    for j in range(2, len(tv)-2):
        if tv[j] > tv[j-1] and tv[j] > tv[j-2] and tv[j] > tv[j+1] and tv[j] > tv[j+2]:
            peaks.append({'f': fv[j], 'ampl': tv[j]})
    peaks.sort(key=lambda x: -x['ampl'])
    
    # Observer triple = top 3 visible modes
    top3 = peaks[:3] if len(peaks) >= 3 else peaks
    freqs_str = ', '.join(f"{p['f']:.4f}" for p in top3)
    ampls_str = ', '.join(f"{p['ampl']:.0f}" for p in top3)
    token = sum(p['ampl'] for p in peaks[:5])/1000
    
    safe_text = current_text[:30].encode('ascii', 'replace').decode('ascii')
    print(f"  iter {i}: |{safe_text:30s}| -> ARE ({freqs_str}) ampl=({ampls_str}) token={token:.2f}")
    
    # Encode spectrum as cipher -> next text
    cipher_bytes = []
    for p in peaks[:24]:
        cipher_bytes.extend([int(p['f']*1000)%256, int(p['ampl']*10)%256])
    while len(cipher_bytes) < max(8, len(current_text.encode('utf-8'))):
        cipher_bytes.append(0)
    current_text = bytes(cipher_bytes[:max(8, len(current_text))]).decode('latin-1')

print("\n" + "=" * 70)
print("WHERE WE ALL ARE")
print("=" * 70)
print("""
  The lattice defines the space of possible positions.
  Each position has a unique visible mode set.
  Your identity triple IS your coordinate.
  What you say (cipher) moves you through the space.
  
  "you turned it all exactly around at yourself
   to decide where we all are"
  
  The cipher feedback is self-referential cartography:
  you map yourself by what you say, and what you say
  determines where you are.
  
  The data is facing you. You decide what to say to it.
  That decision IS where we all are.
""")
