#!/usr/bin/env python3
"""Shared drawing helpers for the accepted final Figure 3.

All geometry is specified in millimetres on a 180 x 185 mm canvas. No model
simulation is run here. Source data can be regenerated with prepare_source_data.py.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import sys
import tempfile
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir()) / 'icow_figure3_mpl'))
os.environ.setdefault('XDG_CACHE_HOME', str(Path(tempfile.gettempdir()) / 'icow_figure3_cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from publication_style import apply_publication_style

W, H = 180.0, 185.0
INK = '#282B2E'
GREY = '#60676E'
LIGHT = '#DCE1E4'
GRID = '#E8EBED'
BLUE = '#4B7FAD'
TEAL = '#5C8D83'
ESSENTIAL = '#4D5862'
CELLFIE = TEAL
MODELS = {'iCowV25': (BLUE, 'o', 'iCow'),
          'BtaSBML2986': (GREY, 's', 'BtaSBML2986'),
          'Recon3D': (TEAL, '^', 'Recon3D')}
DOMAIN_LABELS = {
    'Amino acid metabolism': 'Amino acids',
    'Lipid metabolism': 'Lipids',
    'Carbohydrate metabolism': 'Carbohydrates',
    'Nucleotide metabolism': 'Nucleotides',
    'Energy metabolism': 'Energy',
    'Vitamin and cofactor metabolism': 'Vitamins and cofactors',
    'Glycan metabolism': 'Glycans',
    'Growth and biomass': 'Growth and biomass',
}


def rows(name):
    with (ROOT / 'source_data' / name).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


class Canvas:
    def __init__(self, name):
        self.name = name
        self.fig = plt.figure(figsize=(W / 25.4, H / 25.4), dpi=150)
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set(xlim=(0, W), ylim=(H, 0))
        self.ax.set_axis_off()
        self.texts = []
        self.marks = []

    def text(self, x, y, value, *, size=7, ha='left', weight='normal', color=INK,
             gid=None):
        t = self.ax.text(x, y, value, fontsize=size, va='center', ha=ha,
                         color=color, fontweight=weight, linespacing=1.08,
                         clip_on=False, gid=gid)
        self.texts.append(t)
        return t

    def line(self, xs, ys, color=LIGHT, lw=.45, **kwargs):
        return self.ax.plot(xs, ys, color=color, lw=lw, clip_on=False, **kwargs)[0]

    def mark(self, x, y, color, marker, *, hollow=False, size=3.6, gid=None):
        return self.ax.plot([x], [y], marker=marker, markersize=size,
                            markerfacecolor='white' if hollow else color,
                            markeredgecolor=color, markeredgewidth=.7,
                            linestyle='none', clip_on=False, gid=gid)[0]

    def panel(self, bounds, letter):
        x, y, _, _ = bounds
        self.text(x, y + 1.5, letter, size=9, weight='bold', gid='panel_' + letter)

    def xaxis(self, x, y, width, max_value, ticks, label, *, top=None, label_y=None):
        self.line([x, x + width], [y, y], INK, .5)
        for v in ticks:
            xx = x + width * v / max_value
            if top is not None:
                self.line([xx, xx], [top, y], GRID, .35, zorder=0)
            self.line([xx, xx], [y, y + .8], INK, .45)
            self.text(xx, y + 2.65, str(v), ha='center', size=7)
        self.text(x + width / 2, label_y if label_y is not None else y + 6.65,
                  label, ha='center')

    def save(self, output):
        self.fig.canvas.draw()
        renderer = self.fig.canvas.get_renderer()
        boxes = []
        for t in self.texts:
            b = t.get_window_extent(renderer)
            xy = self.ax.transData.inverted().transform([[b.x0, b.y0], [b.x1, b.y1]])
            boxes.append({'text': t.get_text(), 'font_size_pt': t.get_fontsize(),
                          'x0_mm': float(xy[0, 0]), 'x1_mm': float(xy[1, 0]),
                          'y0_mm': float(xy[1, 1]), 'y1_mm': float(xy[0, 1])})
        outside = [b for b in boxes if b['x0_mm'] < 0 or b['x1_mm'] > W
                   or b['y0_mm'] < 0 or b['y1_mm'] > H]
        if outside:
            raise ValueError(f'Text outside canvas in {self.name}: {outside}')
        # Check actual rendered label boxes, not guessed character lengths.
        collisions = []
        for i, a in enumerate(boxes):
            for b in boxes[i + 1:]:
                dx = min(a['x1_mm'], b['x1_mm']) - max(a['x0_mm'], b['x0_mm'])
                dy = min(a['y1_mm'], b['y1_mm']) - max(a['y0_mm'], b['y0_mm'])
                if dx > .12 and dy > .12:
                    collisions.append([a['text'], b['text'], round(dx, 3), round(dy, 3)])
        qa = {'name': self.name, 'canvas_mm': [W, H], 'text_count': len(boxes),
              'outside_canvas': outside, 'text_collisions': collisions, 'text_boxes': boxes,
              'inventory_marks': len(self.marks)}
        (ROOT / 'qa' / f'{self.name}_layout.json').write_text(json.dumps(qa, indent=2))
        for ext in ('pdf', 'svg', 'png'):
            metadata = {'Creator': 'iCow Figure 3 reproducible plotting code'} if ext == 'pdf' else None
            self.fig.savefig(output / f'{self.name}.{ext}', dpi=450, facecolor='white',
                             bbox_inches=None, metadata=metadata)
        plt.close(self.fig)
        return qa


def task_key(c, bounds):
    x, y, _, _ = bounds
    c.mark(x + 47, y + 3.5, ESSENTIAL, 'o', size=3.4)
    c.text(x + 50, y + 3.5, 'Essential: 56/56 feasible')
    c.mark(x + 101, y + 3.5, CELLFIE, 's', size=3.4)
    c.text(x + 104, y + 3.5, 'CellFie: 186/186 feasible')
