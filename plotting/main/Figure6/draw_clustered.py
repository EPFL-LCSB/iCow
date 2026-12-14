"""Two gene-content summaries above an identical named deviation atlas."""
import math

from common import Canvas, INK, style
from round2_shared import (ROOT, read_review_data, draw_gene_panel,
                           CONTRAST_CMAP, GROUP_COLORS, draw_contrast_key,
                           SHORT_LABELS)


GROUP_KEY = (
    ('Neural and pituitary', 'Neural/pituitary'),
    ('Digestive, liver and kidney', 'Digestive/liver/kidney'),
    ('Blood and immune', 'Blood/immune'),
    ('Reproductive and developmental', 'Reproductive/dev.'),
    ('Muscle and heart', 'Muscle/heart'),
    ('Other contexts', 'Other contexts'),
)


def draw_dendrogram(canvas, data, x=5, y=49, width=11, height=156):
    """Use the saved membership tree and the saved final leaf order."""
    contexts = data['contexts']
    pitch = height / len(contexts)
    positions = {c['output_prefix']: y+(i+.5)*pitch
                 for i, c in enumerate(contexts)}
    initial = data['initial_ids']
    assert set(initial) == set(positions)
    n = len(initial)
    node_y = {i: positions[prefix] for i, prefix in enumerate(initial)}
    node_d = {i: 0.0 for i in range(n)}
    max_distance = math.ceil(max(float(r[2]) for r in data['linkage'])/.05)*.05
    x_for = lambda distance: x+width*(1-distance/max_distance)
    for k, record in enumerate(data['linkage']):
        left, right = int(record[0]), int(record[1])
        distance = float(record[2])
        yl, yr = node_y[left], node_y[right]
        xm = x_for(distance)
        xs = [x_for(node_d[left]), xm, xm, x_for(node_d[right])]
        ys = [yl, yl, yr, yr]
        gid = f'gene_tree_link_{k}'
        canvas.line(xs, ys, color='#92999E', lw=.42, gid=gid)
        node_y[n+k] = (yl+yr)/2
        node_d[n+k] = distance
        canvas.data_marks.append({
            'kind': 'dendrogram_link', 'gid': gid, 'node': n+k,
            'left': left, 'right': right, 'distance': distance,
            'xs_mm': xs, 'ys_mm': ys, 'distance_max': max_distance,
        })
    axis_y = y-2.3
    canvas.line([x, x+width], [axis_y, axis_y], lw=.4)
    for xx, value, ha in ((x, max_distance, 'left'), (x+width, 0, 'right')):
        canvas.line([xx, xx], [axis_y, axis_y-.65], lw=.4)
        canvas.text(xx, axis_y-2.3, f'{value:g}', ha=ha,
                    gid=f'gene_distance_tick_{value:g}')
    canvas.text(18, 43.3, 'Jaccard distance', gid='gene_distance_label')
    canvas.axes.append({
        'kind': 'dendrogram', 'metric': 'gene-entry Jaccard distance',
        'linkage': 'average', 'x_mm': x, 'y_mm': y,
        'width_mm': width, 'height_mm': height,
        'distance_min': 0, 'distance_max': max_distance,
        'leaf_order': [c['output_prefix'] for c in contexts],
    })


def draw_header(canvas, pathways):
    """Keep the categorical key, quantitative key and column metadata distinct."""
    for i, (group, label) in enumerate(GROUP_KEY):
        row, col = divmod(i, 3)
        x, y = 61+col*38, 6.7+row*3.7
        canvas.rect(x, y-.8, 1.6, 1.6, GROUP_COLORS[group],
                    gid=f'group_key_swatch_{i}')
        canvas.text(x+2.4, y, label, gid=f'group_key_label_{i}')
    draw_contrast_key(canvas, x=110, y=14.1, width=62, height=1.4, label=False)
    canvas.text(61, 14.8, 'Difference from median (pp)', gid='contrast_key_label')
    for j, pathway in enumerate(pathways):
        xx = 61+j*9.5
        canvas.text(xx+.6, 40.8, SHORT_LABELS[pathway['id']], rotation=70,
                    ha='left', va='bottom', gid='pathway_label_'+pathway['id'])
        canvas.text(xx+4.75, 43.3, f'{pathway["median"]:.1f}', ha='center',
                    gid='pathway_median_'+pathway['id'])
        canvas.text(xx+4.75, 46.5, str(pathway['parent_count']), ha='center',
                    gid='pathway_parent_n_'+pathway['id'])
    canvas.text(60, 43.3, 'Median (%)', ha='right', gid='median_row_label')
    canvas.text(60, 46.5, 'Parent n', ha='right', gid='parent_row_label')
    canvas.text(18, 46.5, 'Context', gid='context_label')


def draw_atlas(canvas, data):
    """The same geometry and colour normalization in both candidates."""
    contexts, pathways = data['contexts'], data['pathways']
    assert len(contexts) == 60 and len(pathways) == 12
    x, y, width, height = 61.0, 49.0, 114.0, 156.0
    row_pitch, col_pitch = height/60, width/12
    lookup = {p['id']: {v['output_prefix']: v for v in p['values']}
              for p in pathways}
    canvas.panel(5, 40, 'b')
    draw_header(canvas, pathways)
    draw_dendrogram(canvas, data)
    for i, context in enumerate(contexts):
        prefix = context['output_prefix']
        cell_y = y+i*row_pitch
        canvas.text(18, cell_y+row_pitch/2, context['display_name'],
                    color=INK, gid='context_name_'+prefix)
        group = context['display_group']
        strip_gid = 'context_group_'+prefix
        strip = canvas.rect(58, cell_y, 1.8, row_pitch, GROUP_COLORS[group],
                            gid=strip_gid)
        strip.set_edgecolor(GROUP_COLORS[group])
        strip.set_linewidth(.16)
        canvas.data_marks.append({
            'kind': 'group_strip', 'gid': strip_gid, 'output_prefix': prefix,
            'display_group': group, 'x_mm': 58, 'y_mm': cell_y,
            'width_mm': 1.8, 'height_mm': row_pitch,
        })
        for j, pathway in enumerate(pathways):
            record = lookup[pathway['id']][prefix]
            median = float(pathway['median'])
            delta = float(record['pct'])-median
            assert abs(delta-float(record['delta_pp'])) < 1e-9
            assert -50 <= delta <= 50
            xx = x+j*col_pitch
            gid = f'contrast_cell_{pathway["id"]}_{prefix}'
            colour = CONTRAST_CMAP((delta+50)/100)
            cell = canvas.rect(xx, cell_y, col_pitch, row_pitch, colour, gid=gid)
            # Matching fine borders avoid false white seams in PDF renderers.
            cell.set_edgecolor(colour)
            cell.set_linewidth(.16)
            canvas.data_marks.append({
                'kind': 'contrast_cell', 'gid': gid,
                'matrix_gid': 'clustered_contrast_atlas',
                'pathway_id': pathway['id'], 'output_prefix': prefix,
                'count': record['count'], 'denominator': pathway['parent_count'],
                'pct': record['pct'], 'median': median, 'delta_pp': delta,
                'x_mm': xx, 'y_mm': cell_y, 'width_mm': col_pitch,
                'height_mm': row_pitch, 'row': i, 'column': j,
            })
    canvas.axes.append({
        'kind': 'contrast_matrix', 'gid': 'clustered_contrast_atlas',
        'x_mm': x, 'y_mm': y, 'width_mm': width, 'height_mm': height,
        'shape': [60, 12], 'min': -50, 'max': 50, 'center': 0,
        'units': 'percentage points', 'colormap': CONTRAST_CMAP.name,
    })


def build(kind):
    stems = {'spectrum': 'Figure6_1_original_rebuilt',
             'curve': 'Figure6_2_shared_content_curve'}
    data = read_review_data()
    canvas = Canvas(stems[kind], 210)
    draw_gene_panel(canvas, kind=kind)
    draw_atlas(canvas, data)
    return canvas.save()


def main():
    style()
    for kind in ('spectrum', 'curve'):
        result = build(kind)
        print(result['name'], 'collisions', result['text_collisions'],
              'outside', result['outside_canvas'])


if __name__ == '__main__':
    main()
