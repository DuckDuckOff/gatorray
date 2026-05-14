"""
Lattice HRV: treat the FDTD receiver signal as a heartbeat.
Extract "RR intervals" from resonance spike timing.
"""
import json, gzip, numpy as np, math

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs','rb') as f:
    data = json.loads(gzip.decompress(f.read()))

def extract_all():
    pcoords, colors, layer_inds = [], [], []
    for layer in data['layers']:
        layer_inds.append(layer.get('ind',0))
        layer_inds.append(layer.get('parent',0) or 0)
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
    return pcoords, colors, layer_inds

pcoords, colors, layer_inds = extract_all()

def to_gaps(seq, n=None):
    s=[abs(int(round(x))) for x in seq if isinstance(x,(int,float)) and not math.isnan(x) and not math.isinf(x)]
    if not s: return []
    mn,mx=min(s),max(s)
    if mx==mn: return [1]*(n or len(s))
    g=[((x-mn)*5//(mx-mn))+1 for x in s]
    return g[:n] if n else g

# Precompute timing gaps
kf_times=set()
def extract_kf(prop):
    ks=prop.get('k',None)
    if isinstance(ks,list):
        for kf in ks:
            if isinstance(kf,dict) and 's' in kf:
                kf_times.add(kf['t'])
for layer in data['layers']:
    for pk in ['p','r','s','o']:
        prop=layer.get('ks',{}).get(pk,{})
        if prop.get('a'): extract_kf(prop)
    for shape in layer.get('shapes',[]):
        for item in shape.get('it',[]):
            if isinstance(item,dict) and item.get('ty')=='sh' and item.get('ks',{}).get('a'):
                kfl=item['ks'].get('k',[])
                if isinstance(kfl,list):
                    for kf in kfl:
                        if isinstance(kf,dict) and 's' in kf:
                            kf_times.add(kf['t'])
st=sorted(kf_times)
timing_gaps=[max(1,round(st[i]-st[i-1])) for i in range(1,len(st))]

gap_seq=to_gaps(pcoords)[:116]
color_tokens=to_gaps(colors,len(gap_seq))

arrangements=[
    ("Timing gaps", timing_gaps, None),
    ("Path+Color", gap_seq, color_tokens),
    ("Layer hierarchy", to_gaps(layer_inds), None),
]

print("="*60)
print("LATTICE HRV ANALYSIS")
print("="*60)
print()

for name, gaps, tokens in arrangements:
    CELLS=6
    lc=[g*CELLS for g in gaps]
    tc=sum(lc)+1
    
    gmin,gmax=min(gaps),max(gaps)
    gr=gmax-gmin
    c=np.ones(tc)
    idx=0
    for g in gaps:
        nc=g*CELLS
        c[idx:idx+nc]=0.5+1.0*(1.0-(g-gmin)/gr) if gr>0 else 1.0
        idx+=nc
    c[-1]=c[-2]
    
    if tokens:
        tmin,tmax=min(tokens),max(tokens)
        if tmax>tmin:
            idx=0
            for ti in range(min(len(tokens),len(lc))):
                nc=lc[ti]
                norm=(tokens[ti]-tmin)/(tmax-tmin)
                c[idx:idx+nc]*=0.7+0.6*norm
                idx+=nc
    
    for _ in range(3):
        c[1:-1]=0.25*c[:-2]+0.5*c[1:-1]+0.25*c[2:]
    
    dx=1.0; dt=0.4/c.max()
    CFL=dt/dx; cfl2=CFL*CFL; c2=c*c
    
    n_steps=50000
    src=tc//8; rcv=tc-tc//8
    
    t=np.arange(n_steps)*dt
    f_min,f_max=0.002,0.25
    k=(f_max-f_min)/t[-1]
    chirp=np.cos(2*np.pi*(f_min*t+0.5*k*t**2))
    env=np.exp(-((t-t[-1]/2)**2)/(2*(t[-1]/5)**2))
    source=chirp*env
    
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
    
    # Find peaks in received signal
    peaks=[]
    thresh=np.std(rx)*1.5
    for i in range(10,len(rx)-10):
        window=rx[max(0,i-10):min(len(rx),i+10)]
        if rx[i]==np.max(window) and rx[i]>thresh:
            peaks.append(i)
    peaks=np.array(peaks)
    
    if len(peaks)<5:
        print(f"  {name}: too few peaks ({len(peaks)}), skipping")
        continue
    
    peak_times=peaks*dt
    rr_intervals=np.diff(peak_times)
    
    # HRV metrics
    sdnn=np.std(rr_intervals)
    rmssd=np.sqrt(np.mean(np.diff(rr_intervals)**2))
    
    diff_rr=np.diff(rr_intervals)
    sd1=np.std(diff_rr)/np.sqrt(2)
    sd2=np.sqrt(2*np.var(rr_intervals)-0.5*np.var(diff_rr))
    sd1_sd2=sd1/sd2 if sd2>0 else 0
    
    # Spectral
    freqs=np.fft.fftfreq(n_steps,dt)[:n_steps//2]
    spec=np.abs(np.fft.fft(rx))[:n_steps//2]
    
    lf_mask=(freqs>f_min)&(freqs<f_max*0.3)
    hf_mask=(freqs>=f_max*0.3)&(freqs<f_max)
    lf_p=np.sum(spec[lf_mask]**2) if np.any(lf_mask) else 0
    hf_p=np.sum(spec[hf_mask]**2) if np.any(hf_mask) else 0
    lf_hf=lf_p/hf_p if hf_p>0 else float('inf')
    
    # Eigenfrequency spacing
    spec_n=spec/np.max(spec)
    freq_peaks=[]
    for i in range(2,len(spec_n)-2):
        if spec_n[i]>spec_n[i-1] and spec_n[i]>spec_n[i-2] and \
           spec_n[i]>spec_n[i+1] and spec_n[i]>spec_n[i+2] and spec_n[i]>0.05:
            freq_peaks.append(freqs[i])
    
    eigen_rr=np.diff(freq_peaks) if len(freq_peaks)>3 else [0]
    
    print(f"  [{name}]")
    print(f"    Lattice: {len(gaps)} layers, {tc} cells")
    print(f"    Peaks detected: {len(peaks)}")
    print(f"    --- Time-domain HRV (resonance spike intervals) ---")
    print(f"      SDNN:       {sdnn:.6f}")
    print(f"      RMSSD:      {rmssd:.6f}")
    print(f"      SD1:        {sd1:.6f}")
    print(f"      SD2:        {sd2:.6f}")
    print(f"      SD1/SD2:    {sd1_sd2:.4f}")
    print(f"    --- Spectral HRV ---")
    print(f"      LF power:   {lf_p:.1f}")
    print(f"      HF power:   {hf_p:.1f}")
    print(f"      LF/HF:      {lf_hf:.2f}")
    print(f"    --- Eigenfrequency rhythm ---")
    print(f"      Modes:      {len(freq_peaks)}")
    print(f"      Mean spacing: {np.mean(eigen_rr):.6f}")
    print(f"      Std spacing:  {np.std(eigen_rr):.6f}")
    print()

print("="*60)
print("CAGE FINGERPRINT (SDNN / SD1SD2 / LFHF / MODECOUNT)")
print("="*60)
for name, gaps, tokens in arrangements:
    print(f"  {name:20s}: ? / ? / ? / ?")
print()
print("(fill-in above requires full run - see results above)")
