# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from pathlib import Path
import io
import xml.etree.ElementTree as ET

import manuscript_style as hs
import matplotlib.pyplot as plt
import numpy as np

hs.configure(10.5, usetex=False, family='libertine')
plt.rcParams.update({'svg.hashsalt': 'InternalWaveKinematics', 'svg.fonttype': 'path',
                     'legend.frameon': False, 'legend.columnspacing': 1.3})
docs = Path(__file__).resolve().parents[1]


def curve(ax, i, x, y, label, every=1):
    ax.plot(x, y, label=label, **hs.series(i), markersize=4, markevery=every,
            linewidth=1.35, markeredgewidth=1)


def check_layout(fig, key):
    alerts = hs.check_overlaps(fig)
    if alerts:
        raise ValueError(f"{key}: " + ", ".join(alerts))


def save(fig, key, title, description):
    fig.canvas.draw()
    check_layout(fig, key)
    stream = io.BytesIO()
    fig.savefig(stream, format='svg', dpi=200, transparent=True,
                bbox_inches='tight', pad_inches=.07)
    plt.close(fig)
    ns = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', ns)
    ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')
    root = ET.fromstring(stream.getvalue())
    root.attrib = dict(viewBox=root.get('viewBox'), role='img', **{'aria-label': description})
    for index, (tag, content) in enumerate((('title', title), ('desc', description))):
        node = ET.Element('{' + ns + '}' + tag)
        node.text = content
        root.insert(index, node)
    for group in list(root.iter()):
        for el in list(group):
            if el.tag in ('{' + ns + '}metadata', '{' + ns + '}style'):
                group.remove(el)
        for item in group.attrib.pop('style', '').split(';'):
            if ':' in item:
                name, value = item.split(':', 1)
                group.set(name.strip(), value.strip())
        stroke = group.get('stroke', '').upper()
        fill = group.get('fill', '').upper()
        if stroke == hs.SLATE:
            group.set('class', 'axes')
        elif stroke == hs.NAVY:
            group.set('class', 'curve')
        elif fill == hs.WINE:
            group.set('class', 'sample')
        elif fill == hs.INK:
            group.set('class', 'labels')
        if 'id' in group.attrib:
            group.set('id', key + '-' + group.get('id'))
        for k, v in group.attrib.items():
            if k.endswith('}href'):
                assert v.startswith(('#', 'data:image/png;base64,'))
                group.set(k, '#' + key + '-' + v[1:] if v.startswith('#') else ''.join(v.split()))
            elif 'url(#' in v:
                group.set(k, v.replace('url(#', 'url(#' + key + '-'))
    for path in root.findall('.//{' + ns + '}defs/{' + ns + '}path'):
        if path.get('id', '').startswith(key + '-m'):
            path.attrib.pop('stroke', None)
    root.set('stroke-linejoin', 'round')
    root.set('stroke-linecap', 'butt')
    folder = docs / 'figures'
    folder.mkdir(exist_ok=True)

    def normalise(text):
        return ''.join(line.rstrip() + '\n' for line in text.splitlines())

    target = folder / (key + '.svg')
    svg = '<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->\n'
    svg += normalise(ET.tostring(root, encoding='unicode'))
    if not target.exists() or normalise(target.read_text()) != svg:
        target.write_text(svg)
