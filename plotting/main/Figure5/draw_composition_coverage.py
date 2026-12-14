"""Structural composition and input-coverage review alternatives for Figure 5.

All drawing coordinates are in millimetres. No model analyses are performed here.
"""
from common import (ROOT, COLORS, LABELS, METRICS, GROUPS, CLASS_COLORS, DENOMS,
                    INK, Canvas, read_rows, read_orderings, style)


CLASSES = ('biochemical', 'transport', 'boundary')
CLASS_LABELS = ('Biochemical', 'Transport', 'Boundary/exchange')
PARENT_CLASSES = dict(zip(CLASSES, (5805, 3550, 1564)))
ROW_PITCH = 2.65
BAR_HEIGHT = 1.55
PALE_RULE = '#D9DEE2'


def ordered_rows(key):
    rows = read_rows()
    by_id = {row['output_prefix']: row for row in rows}
    order = read_orderings()[key]
    assert len(order) == 60 and set(order) == set(by_id)
    return [by_id[prefix] for prefix in order]


def class_key(canvas, y=10.5):
    for x, cls, label in zip((48, 91, 126), CLASSES, CLASS_LABELS):
        canvas.rect(x, y - .85, 3, 1.7, CLASS_COLORS[cls], gid=f'key_{cls}')
        canvas.text(x + 4.5, y, label, gid=f'key_text_{cls}')


def row_name(canvas, row, y):
    canvas.text(8, y, row['display_name'], gid='name_' + row['output_prefix'])


def vertical_guides(canvas, x, width, y0, y1, scale_max, values):
    for value in values:
        xx = x + width * value / scale_max
        canvas.line([xx, xx], [y0, y1], color=PALE_RULE, lw=.30,
                    gid=f'guide_{x}_{value}', zorder=0)


def class_stack(canvas, row, x, y, width, *, percent=False, parent=False):
    total = sum(row[cls] for cls in CLASSES)
    assert total == row['reactions']
    offset = 0
    for cls in CLASSES:
        count = row[cls]
        w = width * count / DENOMS['reactions']
        gid = f'{row["output_prefix"]}_{cls}'
        canvas.rect(x + offset, y - BAR_HEIGHT/2, w, BAR_HEIGHT,
                    CLASS_COLORS[cls], gid=gid)
        canvas.data_marks.append({
            'kind': 'stacked_class_bar', 'gid': gid,
            'output_prefix': row['output_prefix'], 'component': 'reactions',
            'class': cls, 'count': count, 'denominator': DENOMS['reactions'],
            'plotted_value': 100 * count / DENOMS['reactions'] if percent else count,
            'scale_min': 0, 'scale_max': 100 if percent else DENOMS['reactions'],
            'parent_reference': parent, 'x_mm': x + offset, 'y_mm': y-BAR_HEIGHT/2,
            'width_mm': w, 'height_mm': BAR_HEIGHT, 'baseline_x_mm': x,
            'scale_width_mm': width, 'row_center_y_mm': y,
        })
        offset += w
    return x + offset


def metric_bar(canvas, row, metric, x, y, width, *, parent=False):
    pct = 100 * row[metric] / DENOMS[metric]
    w = width * pct / 100
    gid = f'{row["output_prefix"]}_{metric}'
    canvas.rect(x, y-BAR_HEIGHT/2, w, BAR_HEIGHT, COLORS[metric], gid=gid)
    canvas.data_marks.append({
        'kind': 'retention_bar', 'gid': gid, 'output_prefix': row['output_prefix'],
        'component': metric, 'count': row[metric], 'denominator': DENOMS[metric],
        'plotted_value': pct, 'scale_min': 0, 'scale_max': 100,
        'parent_reference': parent, 'x_mm': x, 'y_mm': y-BAR_HEIGHT/2,
        'width_mm': w, 'height_mm': BAR_HEIGHT, 'baseline_x_mm': x,
        'scale_width_mm': width, 'row_center_y_mm': y,
    })
    return x+w


def numeric_pct(canvas, row, metric, x, y):
    pct = 100 * row[metric] / DENOMS[metric]
    gid = f'{row["output_prefix"]}_{metric}_value'
    canvas.text(x, y, f'{pct:.1f}', ha='center', color=COLORS[metric], gid=gid)
    canvas.data_marks.append({
        'kind': 'retention_number', 'gid': gid,
        'output_prefix': row['output_prefix'], 'component': metric,
        'count': row[metric], 'denominator': DENOMS[metric],
        'plotted_value': pct, 'display_value': f'{pct:.1f}',
        'x_mm': x, 'row_center_y_mm': y,
    })


def library_bar(canvas, row, x, y, width, value_x):
    count = row['n_libraries']
    assert 0 <= count <= 800
    w = width * count / 800
    gid = row['output_prefix'] + '_libraries'
    canvas.rect(x, y-BAR_HEIGHT/2, w, BAR_HEIGHT, '#8F979D', gid=gid)
    canvas.text(value_x, y, f'{count:,}', ha='right', gid=gid+'_value')
    canvas.data_marks.append({
        'kind': 'library_count_bar', 'gid': gid,
        'output_prefix': row['output_prefix'], 'component': 'libraries',
        'count': count, 'plotted_value': count, 'scale_min': 0, 'scale_max': 800,
        'x_mm': x, 'y_mm': y-BAR_HEIGHT/2, 'width_mm': w,
        'height_mm': BAR_HEIGHT, 'baseline_x_mm': x, 'scale_width_mm': width,
        'row_center_y_mm': y, 'label_x_mm': value_x,
    })


def parent_row():
    return {'output_prefix': 'iCowV25', 'display_name': 'iCowV25',
            **DENOMS, **PARENT_CLASSES}


def composition(equal=False):
    rows = ordered_rows('composition')
    stem = 'Figure5_B2_structural_equal' if equal else 'Figure5_B1_structural_reaction_led'
    canvas = Canvas(stem, 225)
    canvas.panel(5, 6, 'a')
    class_key(canvas)
    canvas.text(8, 26, 'Parent model')
    canvas.text(8, 34, 'iCowV25', gid='parent_name')
    parent = parent_row()
    if equal:
        cols = dict(zip(METRICS, ((47,36.5), (91.5,36.5), (136,36.5))))
        headings = ('Reactions', 'Metabolite\nentries', 'Model gene\nentries')
        for metric, heading in zip(METRICS, headings):
            x, width = cols[metric]
            canvas.text(x+width/2, 25, heading, ha='center', color=COLORS[metric])
            if metric == 'reactions':
                class_stack(canvas, parent, x, 34, width, percent=True, parent=True)
            else:
                metric_bar(canvas, parent, metric, x, 34, width, parent=True)
            canvas.text(x+width/2, 39, f'{DENOMS[metric]:,}', ha='center')
            vertical_guides(canvas, x, width, 47, 205.4, 100, (0,50,100))
        for i, row in enumerate(rows):
            y = 48 + i*ROW_PITCH
            row_name(canvas, row, y)
            x, width = cols['reactions']
            class_stack(canvas, row, x, y, width, percent=True)
            for metric in ('metabolites', 'genes'):
                x, width = cols[metric]
                metric_bar(canvas, row, metric, x, y, width)
        for metric in METRICS:
            x, width = cols[metric]
            canvas.xaxis(x, 208, width, 0, 100, (0,50,100))
        canvas.text(111, 218, 'Retained from iCow (%)', ha='center')
    else:
        x, width = 47, 85
        canvas.text(89.5, 25, 'Reactions', ha='center', color=COLORS['reactions'])
        canvas.text(150, 25, 'Metabolite\nentries (%)', ha='center', color=COLORS['metabolites'])
        canvas.text(168, 25, 'Model gene\nentries (%)', ha='center', color=COLORS['genes'])
        end = class_stack(canvas, parent, x, 34, width, parent=True)
        canvas.text(end+1.3, 34, f'{DENOMS["reactions"]:,}')
        canvas.text(150, 34, '100', ha='center', color=COLORS['metabolites'])
        canvas.text(168, 34, '100', ha='center', color=COLORS['genes'])
        vertical_guides(canvas, x, width, 47, 205.4, 10919, (0,5000,10000))
        for i, row in enumerate(rows):
            y = 48 + i*ROW_PITCH
            row_name(canvas, row, y)
            end = class_stack(canvas, row, x, y, width)
            canvas.text(end+1.3, y, f'{row["reactions"]:,}', gid=row['output_prefix']+'_reaction_total')
            numeric_pct(canvas, row, 'metabolites', 150, y)
            numeric_pct(canvas, row, 'genes', 168, y)
        canvas.xaxis(x, 208, width, 0, 10919, (0,5000,10000), label='Reaction entries')
    canvas.panel(5, 43, 'b')
    canvas.line([8,175], [43,43], color=PALE_RULE, lw=.45)
    return canvas.save()


def coverage_rows(rows):
    """Reserve explicit heading rows without compressing any context row."""
    seen = []
    positions = []
    y = 29.2
    for group in GROUPS:
        part = [row for row in rows if row['display_group'] == group]
        assert part
        positions.append(('group', group, y))
        y += 3.5
        for row in part:
            positions.append(('context', row, y))
            seen.append(row['output_prefix'])
            y += ROW_PITCH
        y += .6
    assert seen == [row['output_prefix'] for row in rows]
    return positions


def coverage(equal=False):
    rows = ordered_rows('coverage')
    assert sum(row['n_libraries'] for row in rows) == 4665
    stem = 'Figure5_C2_coverage_equal' if equal else 'Figure5_C1_coverage_reaction_led'
    canvas = Canvas(stem, 225)
    canvas.panel(5, 5, 'a')
    for x, value, label in ((19,62,'Candidate contexts'), (64,60,'Accepted contexts'),
                            (107,2,'Pending task curation'), (152,4665,'RNA-seq libraries')):
        canvas.text(x, 8, f'{value:,}', size=9, ha='center', weight='bold')
        canvas.text(x, 12.5, label, ha='center')
        canvas.data_marks.append({'kind':'coverage_summary', 'label':label,
                                  'count':value, 'x_mm':x, 'row_center_y_mm':8})
    canvas.panel(5, 20, 'b')
    canvas.text(8, 25, 'Context')
    canvas.text(63, 25, 'RNA-seq\nlibraries used', ha='center')
    if equal:
        library_x, library_width, library_value_x = 47, 26, 79
        cols = dict(zip(METRICS, ((83,25.5), (115,25.5), (147,25.5))))
        headings = ('Reactions', 'Metabolite\nentries', 'Model gene\nentries')
        for metric, heading in zip(METRICS, headings):
            x, width = cols[metric]
            canvas.text(x+width/2, 25, heading, ha='center', color=COLORS[metric])
            vertical_guides(canvas, x, width, 31.8, 210.5, 100, (0,50,100))
    else:
        library_x, library_width, library_value_x = 47, 26, 79
        cols = {'reactions': (85,48)}
        canvas.text(109, 25, 'Reactions (%)', ha='center', color=COLORS['reactions'])
        canvas.text(150, 25, 'Metabolite\nentries (%)', ha='center', color=COLORS['metabolites'])
        canvas.text(168, 25, 'Model gene\nentries (%)', ha='center', color=COLORS['genes'])
        vertical_guides(canvas, 85, 48, 31.8, 210.5, 100, (0,50,100))
    vertical_guides(canvas, library_x, library_width, 31.8, 210.5, 800, (0,400,800))
    for kind, value, y in coverage_rows(rows):
        if kind == 'group':
            canvas.text(8, y, value, weight='bold', gid='group_'+str(GROUPS.index(value)))
            continue
        row = value
        row_name(canvas, row, y)
        library_bar(canvas, row, library_x, y, library_width, library_value_x)
        for metric, (x,width) in cols.items():
            end = metric_bar(canvas, row, metric, x, y, width)
            if not equal:
                canvas.text(end+1.0, y, f'{row[metric+"_pct"]:.1f}',
                            color=COLORS[metric], gid=row['output_prefix']+'_reaction_pct')
        if not equal:
            numeric_pct(canvas, row, 'metabolites', 150, y)
            numeric_pct(canvas, row, 'genes', 168, y)
    canvas.xaxis(library_x, 212, library_width, 0, 800, (0,400,800), label='Libraries (n)')
    for metric, (x,width) in cols.items():
        canvas.xaxis(x, 212, width, 0, 100, (0,50,100))
    canvas.text(128 if equal else 109, 218.65, 'Retained from iCow (%)', ha='center')
    return canvas.save()


def main():
    style()
    for equal in (False, True):
        qa = composition(equal)
        print(qa['name'], 'collisions', len(qa['text_collisions']),
              'outside', len(qa['outside_canvas']))
    for equal in (False, True):
        qa = coverage(equal)
        print(qa['name'], 'collisions', len(qa['text_collisions']),
              'outside', len(qa['outside_canvas']))


if __name__ == '__main__':
    main()
