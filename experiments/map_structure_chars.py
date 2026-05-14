"""
Map every stickinary.txt UTF-16 character to TGS structural boundaries.
Find characters that mark layer/shape/keyframe boundaries.
"""
import re, struct, gzip, json

outfile = r'C:\Users\User\AppData\Local\Temp\opencode\structure_map.txt'
out = open(outfile, 'w', encoding='utf-8')

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickinary.txt', 'rb') as f:
    raw = f.read()
text = raw.decode('utf-16-le', errors='replace')

with open(r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs', 'rb') as f:
    compressed = f.read()
decompressed = gzip.decompress(compressed).decode('utf-8')
json_len = len(decompressed)
comp_len = len(compressed)

# Find structural boundaries in decompressed JSON
all_markers = []
for m in re.finditer(r'"ind":(\d+)', decompressed):
    all_markers.append(('layer', int(m.group(1)), m.start()))
for m in re.finditer(r'"t":(\d+\.?\d*)', decompressed):
    all_markers.append(('kf_t', float(m.group(1)), m.start()))
for m in re.finditer(r'"shapes":\[', decompressed):
    all_markers.append(('shapes', 0, m.start()))
for m in re.finditer(r'"c":\[[\d.]', decompressed):
    all_markers.append(('color', 0, m.start()))
for m in re.finditer(r'"nm":"[^"]*"', decompressed):
    all_markers.append(('name', m.group()[5:-1], m.start()))
for m in re.finditer(r'"parent":(\d+)', decompressed):
    all_markers.append(('parent', int(m.group(1)), m.start()))

# Map: for each non-ASCII char, find nearest structural boundary
out.write("=" * 80 + "\n")
out.write("CHARACTERS THAT MARK STRUCTURAL BOUNDARIES\n")
out.write("=" * 80 + "\n\n")

boundary_chars = []
for pos in range(len(text)):
    char = text[pos]
    cp = ord(char)
    if cp < 128:
        continue
    
    byte_comp = pos * 2 + 2
    est_json_off = int((byte_comp / comp_len) * json_len)
    
    # Find nearest structural marker
    best_marker = None
    best_dist = 30
    for marker in all_markers:
        dist = abs(marker[2] - est_json_off)
        if dist < best_dist:
            best_dist = dist
            best_marker = marker
    
    if best_marker:
        mtype, mval, mjson_pos = best_marker
        boundary_chars.append((char, cp, pos, byte_comp, mtype, mval, best_dist, est_json_off))

# Deduplicate - keep one char per marker
seen_markers = set()
unique_bc = []
for entry in sorted(boundary_chars, key=lambda x: x[2]):  # sort by position
    marker_key = (entry[4], entry[5], entry[7] // 10)  # group nearby markers
    if marker_key not in seen_markers:
        seen_markers.add(marker_key)
        unique_bc.append(entry)

out.write("CHAR | CODE    | UTF-16 POS | TYPE      | VALUE          | DIST\n")
out.write("-" * 80 + "\n")
for char, cp, pos, byte_comp, mtype, mval, dist, est_off in unique_bc[:100]:
    detail = str(mval)[:20]
    out.write(f"{char}  U+{cp:04X}  pos {pos:5d}  {mtype:10s}  {detail:15s}  d={dist}\n")

# Now map: which character appears at each LAYER boundary?
out.write("\n\n")
out.write("=" * 80 + "\n")
out.write("CHARACTER AT EACH LAYER START\n")
out.write("=" * 80 + "\n\n")

layer_markers = sorted([m for m in all_markers if m[0] == 'layer'], key=lambda x: x[2])
for mt, layernum, json_pos in layer_markers:
    est_byte = int((json_pos / json_len) * comp_len)
    utf16_pos = max(0, (est_byte - 2) // 2)
    char = text[utf16_pos] if utf16_pos < len(text) else '?'
    cp = ord(char)
    out.write(f"  Layer {layernum:2d}  json_off {json_pos:6d}  -> char {char} U+{cp:04X}  (utf16 pos {utf16_pos})\n")

# Now show: which character marks each KEYFRAME boundary
out.write("\n\n")
out.write("=" * 80 + "\n")
out.write("CHARACTER AT KEYFRAME BOUNDARIES (frame t values)\n")
out.write("=" * 80 + "\n\n")

kf_markers = sorted([m for m in all_markers if m[0] == 'kf_t'], key=lambda x: x[2])
for mt, tval, json_pos in kf_markers[:50]:
    est_byte = int((json_pos / json_len) * comp_len)
    utf16_pos = max(0, (est_byte - 2) // 2)
    char = text[utf16_pos] if utf16_pos < len(text) else '?'
    cp = ord(char)
    out.write(f"  t={str(tval):>8s}  json_off {json_pos:6d}  -> char {char} U+{cp:04X}\n")

# Show the FULL stickinary layout as a character map
out.write("\n\n")
out.write("=" * 80 + "\n")
out.write("FULL CHARACTER MAP (non-ASCII, grouped by layer region)\n")
out.write("=" * 80 + "\n\n")

# Find boundaries between layers in JSON space
layer_boundaries = []
for m in re.finditer(r'"ind":(\d+).*?"nm":"([^"]*)"', decompressed):
    layernum = int(m.group(1))
    nm = m.group(2)
    start = m.start()
    layer_boundaries.append((start, layernum, nm))

# Sort by JSON position
layer_boundaries.sort()

# Map text positions to layers
out.write("UTF-16 RANGE -> LAYER -> CHARACTERS AT BOUNDARIES\n")
out.write("-" * 80 + "\n")

for i in range(len(layer_boundaries)):
    json_start = layer_boundaries[i][0]
    json_end = layer_boundaries[i+1][0] if i+1 < len(layer_boundaries) else json_len
    
    est_byte_start = int((json_start / json_len) * comp_len)
    est_byte_end = int((json_end / json_len) * comp_len)
    
    utf16_start = max(0, (est_byte_start - 2) // 2)
    utf16_end = min(len(text), (est_byte_end - 2) // 2 + 1)
    
    # Only show layers with interesting non-ASCII chars
    interesting = []
    for p in range(utf16_start, min(utf16_end, utf16_start + 100)):
        if ord(text[p]) >= 128 and ord(text[p]) <= 0xFFFF:
            interesting.append((p, text[p], ord(text[p])))
    
    if interesting:
        layernum = layer_boundaries[i][1]
        nm = layer_boundaries[i][2]
        out.write(f"\nLayer {layernum:2d} ({nm:20s})  utf16 [{utf16_start:5d}-{utf16_end:5d}]:\n")
        for p, char, cp in interesting[:8]:
            out.write(f"  pos {p:5d}: {char} U+{cp:04X}\n")

out.close()
print(f"Written to: {outfile}")
