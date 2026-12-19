#!/usr/bin/env python3
r"""Render histogram CSV exports using the root preamble.py.

After running a ch03_*.C macro, run:
    python render_root_histograms.py mc_output
Bin boundaries and counts are read directly from the CSV exports.
"""
from pathlib import Path
import argparse
import sys
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents
            if (p / 'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
apply_style()
import matplotlib.pyplot as plt


def label(text):
    text = text.strip()
    return '$' + text + '$' if text in {'x', 'n_{1}', 'n_{2}', 'n_{3}'} else text


def render(path):
    with path.open(encoding='utf-8') as stream:
        metadata = {}
        for _ in range(4):
            key, value = stream.readline().lstrip('# ').split(':', 1)
            metadata[key] = value.strip()
        data = np.atleast_1d(np.genfromtxt(stream, delimiter=',', names=True))
    fig, ax = plt.subplots(figsize=(7.2, 3.2), layout='constrained')
    if int(metadata['dimension']) == 1:
        edges = np.r_[data['xlow'], data['xhigh'][-1]]
        ax.stairs(data['count'], edges)
    elif int(metadata['dimension']) == 2:
        xs = np.unique(np.r_[data['xlow'], data['xhigh']])
        ys = np.unique(np.r_[data['ylow'], data['yhigh']])
        values = data['count'].reshape(len(xs)-1, len(ys)-1).T
        color = ax.pcolormesh(xs, ys, values, shading='flat')
        fig.colorbar(color, ax=ax, label='Count', pad=.05)
    else:
        raise ValueError(f'Unsupported histogram dimension: {path}')
    ax.set(xlabel=label(metadata['xlabel']), ylabel=label(metadata['ylabel']),
           title=metadata['title'])
    if max(abs(v) for v in ax.get_xlim()) >= 1e5:
        ax.xaxis.set_major_formatter(lambda x, pos: f'{x/1e6:g}')
        ax.set_xlabel(label(metadata['xlabel']) + r' ($10^6$)')
    save_figure(fig, path.with_suffix('.pdf'))
    return path.with_suffix('.pdf')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths', nargs='+', type=Path,
                        help='Histogram CSV files or directories containing them')
    args = parser.parse_args()
    files = sorted({p for item in args.paths for p in
                    (item.glob('*.csv') if item.is_dir() else [item])})
    if not files:
        parser.error('No histogram CSV files found.')
    for path in files:
        print(render(path))


if __name__ == '__main__':
    main()
