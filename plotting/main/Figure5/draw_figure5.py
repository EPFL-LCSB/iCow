"""Selected B2 composition with explicit retention annotations and shared scales.

The source tables are frozen copies of the audited November 30 atlas summary.
All positions are millimetres at publication size. No model analysis is run.
"""
from common import Canvas, COLORS, METRICS, DENOMS, INK, style
from draw_composition_coverage import (
    ordered_rows, class_stack, metric_bar, parent_row, class_key,
    ROW_PITCH, vertical_guides,
)

STEM = 'Figure5_B2_annotated'
WIDTH = 30.5
COLUMNS = dict(zip(METRICS, (47, 91, 135)))
TICKS = (0, 25, 50, 75, 100)


def top_axis(canvas, x, y):
    canvas.axes.append({'x_mm': x, 'y_mm': y, 'width_mm': WIDTH,
                        'min': 0, 'max': 100, 'ticks': list(TICKS),
                        'position': 'top'})
    canvas.line([x, x+WIDTH], [y, y], lw=.5)
    for value in TICKS:
        xx = x + WIDTH*value/100
        canvas.line([xx, xx], [y-.8, y], lw=.45)
        canvas.text(xx, y-2.55, str(value), ha='center',
                    gid=f'top_tick_{x}_{value}')


def annotation(canvas, row, metric, x, y):
    pct = 100*row[metric]/DENOMS[metric]
    value_x = x+38.5
    gid = f'{row["output_prefix"]}_{metric}_percentage'
    canvas.text(value_x, y, f'{pct:.1f}', color=INK, gid=gid, ha='right')
    canvas.data_marks.append({
        'kind': 'retention_number', 'gid': gid,
        'output_prefix': row['output_prefix'], 'component': metric,
        'count': row[metric], 'denominator': DENOMS[metric],
        'plotted_value': pct, 'display_value': f'{pct:.1f}',
        'x_mm': value_x, 'row_center_y_mm': y,
        'parent_reference': row['output_prefix']=='iCowV25',
    })


def main():
    style()
    canvas = Canvas(STEM, 207)
    class_key(canvas, y=7.5)
    headings = ('Reactions', 'Metabolite entries', 'Model gene entries')
    for metric, heading in zip(METRICS, headings):
        x = COLUMNS[metric]
        canvas.text(x+19.25, 14, heading, ha='center', weight='bold')
        canvas.text(x+19.25, 18.5, f'{DENOMS[metric]:,} in parent', ha='center')
    canvas.text(8, 24, 'iCowV25 (parent)', gid='parent_name')
    parent = parent_row()
    for metric in METRICS:
        x = COLUMNS[metric]
        if metric == 'reactions':
            class_stack(canvas, parent, x, 24, WIDTH, percent=True, parent=True)
        else:
            metric_bar(canvas, parent, metric, x, 24, WIDTH, parent=True)
        annotation(canvas, parent, metric, x, 24)
        top_axis(canvas, x, 32)
        vertical_guides(canvas, x, WIDTH, 33, 192, 100, TICKS)

    for i, row in enumerate(ordered_rows('composition')):
        y = 34.5 + i*ROW_PITCH
        canvas.text(8, y, row['display_name'], gid='name_'+row['output_prefix'])
        for metric in METRICS:
            x = COLUMNS[metric]
            if metric == 'reactions':
                class_stack(canvas, row, x, y, WIDTH, percent=True)
            else:
                metric_bar(canvas, row, metric, x, y, WIDTH)
            annotation(canvas, row, metric, x, y)
    for metric in METRICS:
        canvas.xaxis(COLUMNS[metric], 194.5, WIDTH, 0, 100, TICKS)
    canvas.text(110.25, 200.75, 'Retained from iCowV25 (%)', ha='center')
    qa = canvas.save()
    print(qa['name'], 'collisions', len(qa['text_collisions']),
          'outside', len(qa['outside_canvas']))


if __name__ == '__main__':
    main()
