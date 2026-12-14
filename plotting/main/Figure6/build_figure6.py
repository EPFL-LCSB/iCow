"""Final Figure 6: an enlarged prevalence spectrum and the named atlas."""
from common import Canvas, INK, BLUE, style
from round2_shared import (read_review_data, symlog, CONTRAST_CMAP, GROUP_COLORS,
                           draw_contrast_key)
from draw_clustered import draw_dendrogram


PATHWAY_LABELS = {
    'P01': 'Fatty-acid\nelongation',
    'P02': 'Fatty-acid\ndegradation',
    'P03': 'Eicosanoid\nmetabolism',
    'P04': 'Arachidonic\nacid',
    'P05': 'Glycosphingo-\nlipid',
    'P06': 'Bile-acid\nsynthesis',
    'P07': 'Drug\nmetabolism',
    'P08': 'Starch /\nsucrose',
    'P09': 'Gly/Ser/\nAla/Thr',
    'P10': 'Nitrogen\nmetabolism',
    'P11': 'Lysine\ndegradation',
    'P12': 'Taurine/\nhypotaurine',
}
GROUP_KEY = (
    ('Neural and pituitary', 'Neural/pituitary', 0, 0),
    ('Blood and immune', 'Blood/immune', 1, 0),
    ('Muscle and heart', 'Muscle/heart', 2, 0),
    ('Digestive, liver and kidney', 'Digestive/liver/kidney', 0, 1),
    ('Reproductive and developmental', 'Reproductive/dev.', 1, 1),
    ('Other contexts', 'Other contexts', 2, 1),
)


def draw_prevalence(canvas, data):
    x, y, width, height = 65.0, 9.0, 110.0, 18.0
    xmin, xmax, ymax = .5, 60.5, 2200
    x_for = lambda n: x+width*(n-xmin)/(xmax-xmin)
    y_for = lambda count: y+height*(1-symlog(count)/symlog(ymax))
    canvas.panel(5, 5, 'a')
    canvas.text(12, 8, 'Gene entries\n(symlog)', gid='gene_axis_label')
    canvas.text(12, 13.5, '1,755 shared', size=8, weight='bold', color=BLUE,
                gid='shared_gene_count')
    canvas.text(12, 17, '67.0% of union', gid='shared_gene_percentage')
    canvas.text(12, 21.5, 'Contexts per gene', gid='gene_xaxis_label')
    canvas.line([x, x], [y, y+height], lw=.45, gid='gene_yaxis')
    canvas.line([x, x+width], [y, y], lw=.45, gid='gene_xaxis')
    canvas.line([x, x+width], [y+height, y+height], lw=.45, gid='gene_baseline')
    for tick in (0, 1, 10, 100, 1000):
        yy = y_for(tick)
        if tick:
            canvas.line([x, x+width], [yy, yy], color='#E1E5E8', lw=.3,
                        gid=f'gene_grid_{tick}')
        canvas.line([x-.65, x], [yy, yy], lw=.4)
        canvas.text(x-1.5, yy, f'{tick:,}', ha='right', gid=f'gene_ytick_{tick}')
    for tick in (1, 20, 40, 60):
        xx = x_for(tick)
        canvas.line([xx, xx], [y, y-.65], lw=.4)
        canvas.text(xx, 6.5, str(tick), ha='right' if tick == 60 else 'center',
                    gid=f'gene_xtick_{tick}')
    bounds = dict(plot_x_mm=x, plot_y_mm=y, plot_width_mm=width, plot_height_mm=height)
    for record in data['gene_spectrum']:
        n, count = record['n_contexts'], record['gene_entries']
        if n == 0:
            continue
        barwidth = width/60*.78
        xx, yy = x_for(n)-barwidth/2, y_for(count)
        hh = y+height-yy
        gid = f'gene_frequency_{n}'
        canvas.rect(xx, yy, barwidth, hh, BLUE if n == 60 else '#A7AEB5', gid=gid)
        canvas.data_marks.append(dict(kind='gene_frequency_bar', gid=gid,
            n_contexts=n, count=count, x_mm=xx, y_mm=yy,
            width_mm=barwidth, height_mm=hh, **bounds))
    canvas.axes.append(dict(kind='gene_frequency', scale='symlog', base=10,
        linthresh=1, linscale=1, xmin=xmin, xmax=xmax, ymin=0, ymax=ymax, **bounds))


def draw_header(canvas, pathways):
    canvas.panel(5, 24, 'b')
    for i, (group, label, row, col) in enumerate(GROUP_KEY):
        xx, yy = 11+23*col, 25.5+3*row
        canvas.rect(xx, yy-.8, 1.6, 1.6, GROUP_COLORS[group],
                    gid=f'group_key_swatch_{i}')
        canvas.text(xx+2.4, yy, label, gid=f'group_key_label_{i}')
    canvas.text(8, 35.4, 'Difference from median (pp)', gid='contrast_key_label')
    draw_contrast_key(canvas, x=8, y=37.5, width=47, height=1.2, label=False)
    for j, pathway in enumerate(pathways):
        xx = 61+j*9.5
        canvas.text(xx+8.9, 41.5, PATHWAY_LABELS[pathway['id']], rotation=40,
                    ha='right', va='bottom', gid='pathway_label_'+pathway['id'])
        canvas.text(xx+4.75, 43.3, f'{pathway["median"]:.1f}', ha='center',
                    gid='pathway_median_'+pathway['id'])
        canvas.text(xx+4.75, 46.5, str(pathway['parent_count']), ha='center',
                    gid='pathway_parent_n_'+pathway['id'])
    canvas.text(60, 43.3, 'Median (%)', ha='right', gid='median_row_label')
    canvas.text(60, 46.5, 'Parent n', ha='right', gid='parent_row_label')
    canvas.text(18, 46.5, 'Context', gid='context_label')


def draw_atlas(canvas, data):
    contexts, pathways = data['contexts'], data['pathways']
    assert len(contexts) == 60 and len(pathways) == 12
    x, y, width, height = 61.0, 49.0, 114.0, 156.0
    row_pitch, col_pitch = height/60, width/12
    lookup = {p['id']: {v['output_prefix']: v for v in p['values']}
              for p in pathways}
    draw_header(canvas, pathways)
    draw_dendrogram(canvas, data)
    for i, context in enumerate(contexts):
        prefix = context['output_prefix']
        cell_y = y+i*row_pitch
        canvas.text(18, cell_y+row_pitch/2, context['display_name'],
                    color=INK, gid='context_name_'+prefix)
        group = context['display_group']
        strip_gid = 'context_group_'+prefix
        strip = canvas.rect(58, cell_y, 1.8, row_pitch, GROUP_COLORS[group], gid=strip_gid)
        strip.set_edgecolor(GROUP_COLORS[group])
        strip.set_linewidth(.16)
        canvas.data_marks.append(dict(kind='group_strip', gid=strip_gid,
            output_prefix=prefix, display_group=group, x_mm=58, y_mm=cell_y,
            width_mm=1.8, height_mm=row_pitch))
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
            cell.set_edgecolor(colour)
            cell.set_linewidth(.16)
            canvas.data_marks.append(dict(kind='contrast_cell', gid=gid,
                matrix_gid='clustered_contrast_atlas', pathway_id=pathway['id'],
                output_prefix=prefix, count=record['count'],
                denominator=pathway['parent_count'], pct=record['pct'],
                median=median, delta_pp=delta, x_mm=xx, y_mm=cell_y,
                width_mm=col_pitch, height_mm=row_pitch, row=i, column=j))
    canvas.axes.append(dict(kind='contrast_matrix', gid='clustered_contrast_atlas',
        x_mm=x, y_mm=y, width_mm=width, height_mm=height, shape=[60, 12],
        min=-50, max=50, center=0, units='percentage points', colormap=CONTRAST_CMAP.name))


def main():
    style()
    data = read_review_data()
    canvas = Canvas('Figure6_final', 210)
    draw_prevalence(canvas, data)
    draw_atlas(canvas, data)
    result = canvas.save(output_subdir='.')
    print(result['name'], 'collisions', result['text_collisions'],
          'outside', result['outside_canvas'])


if __name__ == '__main__':
    main()
