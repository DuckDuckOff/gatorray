"""
Cipher feedback: spectral profile of text A becomes the text for pass B.
The text encodes ITS OWN resonant fingerprint and feeds it back.
Observer identity = the 3 eigenmodes they are at their position.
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

def run_text(text, src_pos='auto', rcv_pos='auto', n_steps=50000):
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
    sp_s=np.abs(np.fft.fft(signal))[:n_steps//2]
    trans=sp/(sp_s+1e-10)
    valid=(f>0.001)&(f<0.25)
    fv=f[valid]; tv=trans[valid]; sv=sp[valid]
    peaks=[]
    for i in range(2,len(tv)-2):
        if tv[i]>tv[i-1] and tv[i]>tv[i-2] and tv[i]>tv[i+1] and tv[i]>tv[i+2] and tv[i]>0.05:
            peaks.append({'f':fv[i],'ampl':tv[i],'energy':sv[i]})
    peaks.sort(key=lambda x:-x['ampl'])
    token=sum(p['ampl'] for p in peaks[:5])/1000
    return {'peaks':peaks,'token':token,'rcv':rcv,'full_spec':trans,'full_freqs':f}

def spectral_to_cipher(peaks, n_bytes=64):
    """Encode eigenmode profile as a cipher text string.
    Each peak's frequency and amplitude become 2 bytes.
    The observer's identity = the 3 eigenmodes they are.
    """
    cipher_bytes = []
    for p in peaks[:32]:  # up to 32 modes
        f_byte = int(p['f'] * 1000) % 256
        a_byte = int(p['ampl'] * 10) % 256
        cipher_bytes.extend([f_byte, a_byte])
    # Pad or truncate to exact length
    while len(cipher_bytes) < n_bytes:
        cipher_bytes.append(0)
    return bytes(cipher_bytes[:n_bytes]).decode('latin-1')

def cipher_feedback(text, iterations=6, n_steps=30000):
    """Each iteration: run text -> encode spectrum as cipher -> run cipher."""
    print(f"\nCIPHER FEEDBACK LOOP")
    print(f"  Starting text: '{text[:50]}'")
    print(f"  {'iter':>4s} | {'token':>8s} | {'top 3 freqs':>35s} | {'top 3 ampls':>20s} | {'observer triple':>20s}")
    print("  " + "-"*100)
    
    current = text
    for i in range(iterations):
        r = run_text(current, n_steps=n_steps)
        top3 = r['peaks'][:3] if len(r['peaks'])>=3 else r['peaks'] + [{'f':0,'ampl':0}]*(3-len(r['peaks']))
        
        # The observer IS the 3 eigenmodes they see at their position
        observer = [f"{p['f']:.4f}" for p in top3]
        
        freqs_str = ', '.join(f"{p['f']:.6f}" for p in top3)
        ampls_str = ', '.join(f"{p['ampl']:.1f}" for p in top3)
        print(f"  {i:4d} | {r['token']:8.2f} | {freqs_str:>35s} | {ampls_str:>20s} | {', '.join(observer):>20s}")
        
        # Encode spectrum as cipher and feed back
        cipher = spectral_to_cipher(r['peaks'], max(8, len(current.encode('utf-8'))))
        prev_r = r
        current = cipher
            
    print("")

# ── Run it ──
print("="*65)
print("CIPHER FEEDBACK: text encodes its own fingerprint")
print("="*65)

cipher_feedback("hello", iterations=8)

cipher_feedback("in hell ill be good company", iterations=8)

cipher_feedback("CAACAgIAAxkBAAKvJmoF2JcDZWsP8ZC-zsLdeubvyMmTAAIyCQACGELuCBH7jHXvmOfaOwQ", iterations=8)

# ── Observer triple analysis at multiple positions ──
print("="*65)
print("OBSERVER IDENTITY: what 3 eigenmodes ARE you at each position?")
print("  (same input 'hello' at different rcv)")
print("="*65)
print(f"  {'rcv':>4s} | {'observer triple (3 modes you ARE)':>45s} | {'their ampls':>25s} | {'token':>8s}")
print("  " + "-"*90)
for rcv in range(0, min(tc, 1000), 100):
    r = run_text("hello", rcv_pos=rcv, n_steps=15000)
    top3 = r['peaks'][:3] if len(r['peaks'])>=3 else r['peaks'] + [{'f':0,'ampl':0}]*(3-len(r['peaks']))
    freqs_str = ', '.join(f"{p['f']:.4f}" for p in top3)
    ampls_str = ', '.join(f"{p['ampl']:.0f}" for p in top3)
    print(f"  {rcv:4d} | {freqs_str:>45s} | {ampls_str:>25s} | {r['token']:8.2f}")

# ── E8-inspired: which 3 do YOU see right now? ──
print("\n" + "="*65)
print("YOUR CURRENT OBSERVER TRIPLE (at default rcv)")
print("="*65)
for text in ["hello", "nothing", "the lattice is the constitution", "in hell ill be good company"]:
    r = run_text(text, n_steps=30000)
    top3 = r['peaks'][:3]
    print(f"  '{text[:45]:45s}' -> you ARE f={top3[0]['f']:.4f}, {top3[1]['f']:.4f}, {top3[2]['f']:.4f}  token={r['token']:.2f}")
    print(f"    identity: observer@{r['rcv']} tuning into these 3 modes")

print("\n" + "="*65)
print("KEY INSIGHT")
print("="*65)
print("""
  The observer doesn't COLLECT the token emission.
  The observer IS the token emission.
  Your position determines which 3 eigenmodes you become.
  Another observer at a different position also sees 3 --
    but they ARE a different 3.
  
  The receiver (rcv) is not a measurement tool.
  It is an identity coordinate in the lattice.
""")
