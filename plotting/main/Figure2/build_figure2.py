#!/usr/bin/env python3
"""Selected Figure 2: editable vectors at 180 x 185 mm, using audited snapshots."""
from pathlib import Path
import csv
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter

import publication_style as ps
import panel_circular_final

HERE = Path(__file__).resolve().parent
W, H = 180., 185.
INK, BLUE, GREY = '#252525', '#4B7FAD', '#62666A'
SOURCE_COLORS = ['#B6BDC3', '#4B7FAD', '#8CAFCB']
FIELDS = ['homology_seed', 'kegg_mapped_to_bigg', 'kegg_retained_id']


def configure():
    ps.apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'])
    plt.rcParams.update({
        'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 7,
        'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.linewidth': .5,
        'xtick.major.width': .5, 'ytick.major.width': .5,
        'xtick.major.size': 2, 'ytick.major.size': 2,
        'pdf.fonttype': 42, 'svg.fonttype': 'none', 'savefig.bbox': None,
        'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK,
        'ytick.color': INK, 'axes.edgecolor': INK,
    })


def text(fig, x, y, label, size=7, color=INK, **kwargs):
    return fig.text(x/W, 1-y/H, label, fontsize=size, color=color,
                    va='center', fontfamily='Arial', **kwargs)


def letter(fig, label, top):
    obj = text(fig, 4, top+4.5, label, weight='bold')
    obj.set_gid('panel_'+label+'_letter')


def history(fig, data):
    letter(fig, 'a', 0)
    ax = fig.add_axes([17/W, 1-30/H, 115/W, 24/H])
    ax.set_gid('panel_a_reconstruction_trajectories')
    hist = data['history']
    assert hist['versions'] == list(range(1, 26))
    assert hist['reactions'][-1] == 10919 and hist['metabolites'][-1] == 7432
    ax.plot(hist['versions'], hist['reactions'], color=BLUE, lw=1.05,
            marker='o', markersize=2.2, markeredgewidth=0)
    ax.plot(hist['versions'], hist['metabolites'], color=GREY, lw=.95,
            linestyle=(0, (3, 1.6)), marker='o', markersize=2., markeredgewidth=0)
    ax.set_xlim(.7, 25.5)
    ax.set_ylim(0, 12000)
    ax.set_xticks([1, 5, 10, 15, 20, 25])
    ax.set_yticks([0, 4000, 8000, 12000])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda n, _: f'{n:,.0f}'))
    ax.tick_params(pad=2)
    ax.set_xlabel('Reconstruction version', labelpad=3)
    ax.set_ylabel('Count', labelpad=4)
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines['left'].set_bounds(0, 12000)
    ax.spines['bottom'].set_bounds(1, 25)
    for value, label, color in [(10919, '10,919 reactions', '#37678F'),
                                (7432, '7,432 metabolite\nentries', GREY)]:
        text(fig, 137, 6+24*(1-value/12000), label, color=color, linespacing=1.05)
    return {'bounds_mm': [17, 6, 115, 24], 'ylim': [0, 12000], 'data': hist}


def comparison(fig, data, top=140):
    letter(fig, 'c', top)
    ax = fig.add_axes([0, 0, 1, 45/H])
    ax.set_gid('panel_c_composition_and_concordance')
    ax.set_xlim(0, W)
    ax.set_ylim(45, 0)
    ax.set_aspect('equal')
    ax.axis('off')
    def txt(x, y, label, **kwargs):
        return ax.text(x, y, label, fontsize=7, fontfamily='Arial', color=INK,
                       va='center', ha=kwargs.pop('ha', 'center'), clip_on=False, **kwargs)
    def line(x0, y0, x1, y1, color=INK, lw=.5):
        ax.plot([x0,x1], [y0,y1], color=color, lw=lw)
    txt(90, 4.5, '7,936 shared reaction IDs')
    left, width, maximum = 32, 112, 8500
    x = lambda n: left+n/maximum*width
    rows = sorted(data['brown_swiss'], key=lambda row: 'Brown' in row['model'])
    metadata = []
    for row, model, upper, exclusive in zip(rows, ['iCow V3', 'iCow.ch V3'], [11, 23], [30,143]):
        lower = upper+5
        total = int(row['total_reactions'])
        assert sum(int(row[key]) for key in FIELDS) == total == 7936+exclusive
        txt(29, (upper+lower)/2, model, ha='right')
        offset = 0
        for field, color in zip(FIELDS, SOURCE_COLORS):
            value = int(row[field])
            ax.add_patch(Rectangle((x(offset), upper-1.8), value/maximum*width, 3.6,
                                   facecolor=color, edgecolor='none'))
            if offset:
                line(x(offset), upper-1.8, x(offset), upper+1.8, color='white', lw=.35)
            offset += value
        txt(x(total)+2, upper, f'{total:,}', ha='left')
        ax.add_patch(Rectangle((left, lower-1.6), 7936/maximum*width, 3.2,
                               facecolor='#E3E6E8', edgecolor='none'))
        ax.add_patch(Rectangle((x(7936), lower-1.6), exclusive/maximum*width, 3.2,
                               facecolor='#454B50', edgecolor='none'))
        txt(left+(x(7936)-left)*.48, lower, f'{100*7936/total:.1f}% shared')
        line(x(7936+exclusive/2), lower, 146, lower, color='#727B82', lw=.45)
        txt(149, lower, f'{exclusive} exclusive', ha='left')
        metadata.append({'model':model, 'source_counts':{key:int(row[key]) for key in FIELDS},
                         'total_ids':total, 'shared_ids':7936, 'exclusive_ids':exclusive,
                         'shared_fraction':7936/total, 'shared_width_mm':7936/maximum*width,
                         'exclusive_width_mm':exclusive/maximum*width})
    line(left, 33, x(maximum), 33)
    for value in [0,4000,8000]:
        line(x(value),33,x(value),33.7)
        txt(x(value),36.3,f'{value:,}')
    txt(149,36.3,'Reactions',ha='left')
    for pos, label, color in zip([32,77,126], ['Homology','KEGG to BiGG','KEGG identifiers'], SOURCE_COLORS):
        ax.add_patch(Rectangle((pos,40.55),3.1,1.9,facecolor=color,edgecolor='none'))
        txt(pos+4.6,41.5,label,ha='left')
    return {'bounds_mm':[0,top,W,45], 'count_axis_range':[0,maximum],
            'models':metadata, 'percentage_axis':False, 'minimum_exclusive_width_applied':False}


CAPTION = '''Figure 2 | Reconstruction, metabolic content and matched-stage concordance of iCow.

a, Reactions and compartment-specific metabolite entries across 25 reconstruction checkpoints, ending at 10,919 and 7,432, respectively. Checkpoint spacing does not represent elapsed time. Count-neutral curation can change bounds, gene associations and annotations.

b, The largest harmonized metabolic families, including ties at rank 20: 21 families with at least 84 reactions. Radial bar length encodes distinct reaction counts on a common linear scale. Colours and letter codes identify display groups; sector widths reflect the number of displayed families. The existing project crosswalk defines family membership, with reaction IDs deduplicated within families. Families overlap: 4,392 memberships represent 4,230 distinct reactions. Sector areas therefore do not represent fractions of the complete model. The full family inventory and compartment matrix accompany the source data.

c, Matched V3 iCow and iCow.ch (Brown Swiss) drafts. Upper bars show source composition; lower bars show shared and exclusive reaction IDs. Both use the same reaction-count axis and describe separate classifications. The 7,936 shared IDs represent 99.6% of iCow (7,966 IDs) and 98.2% of iCow.ch (8,079 IDs). Exclusive counts are 30 and 143; their segment widths retain the true proportions. Each exclusive set includes one reaction with a stoichiometric counterpart under another ID. Both reconstructions use Recon3D; iCow.ch KEGG integration reuses historical iCow reaction definitions and compound mappings. This comparison describes reconstruction concordance within that shared framework.
'''


def main():
    configure()
    data = json.loads((HERE/'data.json').read_text())
    fig = plt.figure(figsize=(W/25.4,H/25.4),facecolor='white')
    a = history(fig,data)
    letter(fig,'b',40)
    b = panel_circular_final.draw(fig,data,40,H)
    fig.axes[-1].set_gid('panel_b_metabolic_families')
    c = comparison(fig,data)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for obj in fig.findobj(match=matplotlib.text.Text):
        if not obj.get_visible() or not obj.get_text(): continue
        bounds=obj.get_window_extent(renderer)
        assert bounds.x0>=-1 and bounds.y0>=-1 and bounds.x1<=fig.bbox.width+1 and bounds.y1<=fig.bbox.height+1, obj.get_text()
    for ext in ['pdf','svg','png']:
        fig.savefig(HERE/f'Figure2_final.{ext}',dpi=450,bbox_inches=None,facecolor='white')
    plt.close(fig)
    assert len(CAPTION.split())<300
    (HERE/'Figure2_caption.txt').write_text(CAPTION)
    meta={'size_mm':[W,H], 'caption_word_count':len(CAPTION.split()),
          'color_space':'RGB', 'data_sha256':hashlib.sha256((HERE/'data.json').read_bytes()).hexdigest(),
          'history':a,'architecture':b,'comparison':c,
          'status':'Selected Figure 2B with accepted merged comparison panel',
          'typography':'Arial, 7 pt primary labels; 6.5 pt radial scale; live text',
          'journal_artwork_guide':'https://www.nature.com/documents/NRJs-guide-to-preparing-final-artwork.pdf'}
    (HERE/'design_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps({'exports':['pdf','svg','png'],'size_mm':[W,H],'caption_words':len(CAPTION.split())}))


if __name__=='__main__': main()
