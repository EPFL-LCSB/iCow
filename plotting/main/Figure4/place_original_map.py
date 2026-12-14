#!/usr/bin/env python3
"""Place the authored SVG into selected Figure 4 version 1 without its border.

Only the four export-border rectangles are removed. All other source elements
are inserted verbatim. An outer viewport uniformly scales and positions it.
"""
from pathlib import Path
import copy
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SVG = 'http://www.w3.org/2000/svg'
ET.register_namespace('', SVG)
ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')
PT = 72/25.4
STEM = 'Figure4_version1_original_Escher'


def main():
    source = ROOT/'assets/escher_original_full.svg'
    original_text = source.read_text()
    raw_svg = re.sub(r'^<\?xml[^>]*>\s*', '', original_text)
    original = ET.fromstring(raw_svg)
    assert original.get('viewBox') == '0 0 6722 3313.1'
    border_elements = [
        '<rect id="dragleft" y="100" width="100" height="3113.1"/>',
        '<rect id="dragright" x="6622" y="100" width="100" height="3113.1"/>',
        '<rect x="100" width="6522" height="100"/>',
        '<rect x="100" y="3213.1" width="6522" height="100"/>',
    ]
    for element in border_elements:
        assert raw_svg.count(element) == 1
        raw_svg = raw_svg.replace(element, '')
    tree = ET.parse(ROOT/'assets/version1_accepted_layout.svg')
    root = tree.getroot()
    adapted = next(e for e in root if e.get('id') == 'escher_panel')
    root.remove(adapted)
    # Isolate Matplotlib's universal join rule from the authored map. This has
    # no effect on chart objects, all of which are already inside figure_1.
    for style in root.iter(f'{{{SVG}}}style'):
        assert style.text == '*{stroke-linejoin: round; stroke-linecap: butt}'
        style.text = '#figure_1 *{stroke-linejoin: round; stroke-linecap: butt}'
    letter = copy.deepcopy(next(e for e in root.iter() if e.get('id') == 'panel_b'))
    letter.set('id', 'panel_a')
    text = next(letter.iter(f'{{{SVG}}}text'))
    text.text = 'a'
    y = float(text.get('y')) - 88*PT
    text.set('y', str(y))
    text.attrib.pop('transform')
    root.append(letter)
    slot = ET.SubElement(root, f'{{{SVG}}}g', {'id': 'original_escher_slot'})
    serialized = ET.tostring(root, encoding='unicode')
    marker = '<g id="original_escher_slot" />'
    assert serialized.count(marker) == 1
    width_mm = 170
    height_mm = width_mm*3313.1/6722
    placement = (f'<svg id="original_escher_placement" x="{5*PT}" y="{8*PT}" '
                 f'width="{width_mm*PT}" height="{height_mm*PT}" '
                 'viewBox="0 0 6722 3313.1">\n'+raw_svg+'\n</svg>')
    # Source text is exact apart from the four explicitly removed rectangles.
    final = serialized.replace(marker, placement)
    assert raw_svg in final
    target = ROOT/f'{STEM}.svg'
    target.write_text('<?xml version="1.0" encoding="UTF-8"?>\n'+final)
    print(target)


if __name__ == '__main__':
    main()
