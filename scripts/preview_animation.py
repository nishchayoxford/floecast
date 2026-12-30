"""Render a static and animated preview from one authentic held-out path."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from pyproj import Geod

COLORS = {'observed': '#f0fafc', 'persistence': '#efb797', 'wind_calibrated': '#72e4e3', 'dynamic': '#8eacf7'}
NAMES = {'observed': 'GPS', 'persistence': 'Persistence', 'wind_calibrated': 'Calibrated wind', 'dynamic': 'Dynamic'}


def main():
    case = json.loads(Path('data/sample/case.json').read_text())
    paths = pd.read_csv('results/trajectories.csv')
    paths = paths[paths.case_id == case['case_id']]
    frames = {}
    for name in COLORS:
        p = paths[paths.model == name].sort_values('lead_h')
        assert p.lead_h.tolist() == list(range(73)), name
        a, _, d = Geod(ellps='WGS84').inv(np.full(len(p), case['lon0']), np.full(len(p), case['lat0']),
                                          p.lon.to_numpy(), p.lat.to_numpy())
        frames[name] = np.column_stack((d / 1000 * np.sin(np.deg2rad(a)), d / 1000 * np.cos(np.deg2rad(a))))
    points = np.vstack(list(frames.values())); span = max(np.ptp(points, axis=0))
    middle = (points.max(axis=0) + points.min(axis=0)) / 2
    fig = plt.figure(figsize=(10, 4), dpi=135, facecolor='#071722')
    ax = fig.add_axes([.495, .13, .48, .74], facecolor='#0a1f2d')
    ax.set_aspect('equal'); ax.set(xlim=middle[0] + np.array([-.57, .57]) * span,
                                   ylim=middle[1] + np.array([-.57, .57]) * span)
    ax.grid(True, color='#234251', lw=.6)
    for side in ax.spines.values():
        side.set_color('#365460')
    ax.tick_params(colors='#9fb9c3', labelsize=8)
    ax.set_xlabel('Local east [km]', color='#afc3c9', fontsize=8)
    ax.set_ylabel('Local north [km]', color='#afc3c9', fontsize=8)
    fig.text(.065, .81, 'INDEPENDENT ARCTIC DRIFT STUDY', color='#72e4e3', family='monospace', size=9)
    fig.text(.059, .65, 'FloeCast', color='#edf8fa', family='DejaVu Serif', weight='bold', size=38)
    fig.text(.063, .49, 'Predicting the motion\nof Arctic sea ice', color='#c6d9df', size=17, linespacing=1.3)
    fig.text(.065, .36, 'MOSAiC  ·  L1  ·  April 2020', color='#a5bdc6', family='monospace', size=9)
    for i, (name, color) in enumerate(COLORS.items()):
        fig.text(.068 + (i % 2) * .17, .269 - (i // 2) * .069, NAMES[name], color=color, size=10)
    stamp = fig.text(.065, .10, '', color='#a5bdc6', size=8)
    lines, dots = {}, {}
    for name, color in COLORS.items():
        ax.plot(*frames[name].T, color=color, linewidth=.9, alpha=.23)
        style = {'observed':'solid', 'persistence':'dashed', 'wind_calibrated':'solid', 'dynamic':'dashdot'}[name]
        lines[name], = ax.plot([], [], color=color, linewidth=2., linestyle=style)
        dots[name], = ax.plot([], [], 'o', ms=4, color=color)
    folder = Path('docs/assets'); folder.mkdir(parents=True, exist_ok=True)
    images = []
    for hour in range(0, 73, 3):
        for name in COLORS:
            data = frames[name][:hour + 1]
            lines[name].set_data(*data.T)
            dots[name].set_data(data[-1:, 0], data[-1:, 1])
        stamp.set_text(f'ERA5-FORCED HINDCAST  /  +{hour:02d} h')
        fig.canvas.draw()
        img = Image.fromarray(np.asarray(fig.canvas.buffer_rgba()).copy()).convert('RGB')
        images.append(img.resize((900, 360), Image.Resampling.LANCZOS))
    fig.savefig(folder / 'floecast-banner.png', dpi=135, facecolor=fig.get_facecolor(), metadata={'Software': 'FloeCast'})
    gif = folder / 'drift-preview.gif'
    images[0].save(gif, save_all=True, append_images=images[1:], duration=[100] * 24 + [1000], loop=0, optimize=True)
    with Image.open(gif) as image:
        assert image.n_frames == 25 and image.size == (900, 360)
    print(f'Verified 25 frames at three-hour leads from {case["case_id"]}')


if __name__ == '__main__':
    main()
