"""Gatorray engine: lattice builder from TGS"""

import gzip
import json
import math
import numpy as np

TGS_PATH = r'C:\Users\User\Desktop\spacepapes\RESEARCH\FDTD-Wave-prop\Assets\stickergator.tgs'
CELLS = 6  # cells per gap unit

class Gatorray:
    def __init__(self, tgs_path=None):
        self.tgs_path = tgs_path or TGS_PATH
        self._load()
        self._build()

    def _load(self):
        with open(self.tgs_path, 'rb') as f:
            self.json_data = json.loads(gzip.decompress(f.read()))
        self.pcoords = []
        self.colors = []
        for layer in self.json_data['layers']:
            for shape in layer.get('shapes', []):
                for item in shape.get('it', []):
                    if isinstance(item, dict):
                        if item.get('ty') == 'sh':
                            ks = item.get('ks', {})
                            if ks.get('a'):
                                for kf in ks.get('k', []):
                                    if isinstance(kf, dict) and 's' in kf:
                                        for sd in kf['s']:
                                            for vert in sd.get('v', []):
                                                for c in vert:
                                                    if isinstance(c, (int, float)):
                                                        self.pcoords.append(c)
                        if item.get('ty') == 'fl':
                            c = item.get('c', {}).get('k', [])
                            if isinstance(c, list) and len(c) >= 3 and all(isinstance(x, (int, float)) for x in c):
                                self.colors.extend(c[:3])

    def _to_gaps(self, seq, n=None):
        g = sorted(set(int(abs(round(x))) for x in seq if isinstance(x, (int, float)) and math.isfinite(x)))
        if not g:
            return [1] * (n or len(seq))
        if len(g) == 1:
            return [1] * (n or len(seq))
        G = max(g) - min(g)
        scaled = [((x - min(g)) * 5 // G) + 1 for x in g]
        if not scaled:
            return [1] * (n or 1)
        return (scaled * n)[:n] if n else scaled

    def _build(self):
        self.gap_seq = self._to_gaps(self.pcoords, 116)
        self.color_tokens = self._to_gaps(self.colors, len(self.gap_seq))
        self.lc = [g * CELLS for g in self.gap_seq]
        self.tc = sum(self.lc) + 1
        gmin, gmax = min(self.gap_seq), max(self.gap_seq)
        gr = gmax - gmin
        self.c = np.ones(self.tc)
        idx = 0
        for g in self.gap_seq:
            nc = g * CELLS
            self.c[idx:idx+nc] = 0.5 + 1.0 * (1.0 - (g - gmin) / gr) if gr > 0 else 1.0
            idx += nc
        self.c[-1] = self.c[-2]
        if self.color_tokens:
            tmin, tmax = min(self.color_tokens), max(self.color_tokens)
            if tmax > tmin:
                idx = 0
                for ti in range(min(len(self.color_tokens), len(self.lc))):
                    nc = self.lc[ti]
                    self.c[idx:idx+nc] *= 0.7 + 0.6 * (self.color_tokens[ti] - tmin) / (tmax - tmin)
                    idx += nc
        for _ in range(3):
            self.c[1:-1] = 0.25 * self.c[:-2] + 0.5 * self.c[1:-1] + 0.25 * self.c[2:]
        self.dx = 1.0
        self.dt = 0.4 / self.c.max()
        self.CFL = self.dt / self.dx
        self.cfl2 = self.CFL ** 2
        self.c2 = self.c ** 2
        self.n_layers = len(self.gap_seq)
        self.n_cells = self.tc
