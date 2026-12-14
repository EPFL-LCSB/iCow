"""Regenerate Supplementary Figs. 1–4 and the data specification for Supplementary Table 9.

Run with numpy, scipy and matplotlib, e.g.
  python build_pathway_atlas.py --workbook-spec /tmp/icow_table9.json
The optional workbook specification contains the tabulated values for Supplementary Table 9.
The packaged November input snapshot allows rebuilding outside the project tree.
"""
import argparse
import csv
import gzip
import hashlib
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform

OUT = Path(__file__).resolve().parents[1]

DATA = OUT / 'data/pathway_atlas'
CODE = OUT / 'code'
LINKS = {
    'contexts.tsv': 'contexts.tsv', 'accepted_exact_memberships.json.gz': 'frozen_inputs/accepted_exact_memberships.json.gz',
    'reference_observations.tsv': 'all_pathway_values.tsv', 'gene_prevalence.tsv': 'gene_prevalence.tsv',
    'pathway_reaction_memberships.tsv': 'pathway_reaction_memberships.tsv'
}
BLUE, NEUTRAL, BRICK = '#3F739F', '#F7F7F5', '#A45C60'
CMAP = LinearSegmentedColormap.from_list('iCow retention', [BRICK, NEUTRAL, BLUE], N=1025)
INK = '#252525'
WIDTH, HEIGHT = 180, 211
GUTTER, RIGHT, FIRST, LAST = 36.4, 1.05, 54, 210.0
FACE = 'Liberation Sans' if 'Arial' not in {f.name for f in matplotlib.font_manager.fontManager.ttflist} else 'Arial'
PATH_FONT = 6.4

# Identical to the tissue-group key in the accepted main Figure 6.
GROUPS = {
    'Neural and pituitary': ('Neural / pituitary', '#4D7DA3'),
    'Digestive, liver and kidney': ('Digestive / liver / kidney', '#D29A57'),
    'Blood and immune': ('Blood / immune', '#638D72'),
    'Reproductive and developmental': ('Reproductive / developmental', '#8E76A4'),
    'Muscle and heart': ('Muscle / heart', '#A96B72'),
    'Other contexts': ('Other contexts', '#A7AAAC'),
}

TITLES = (
    'Drug and steroid metabolism across context models.',
    'Bile-acid synthesis and the pentose phosphate pathway.',
    'Fatty-acid elongation and degradation across context models.',
    'Variable and constant subsystem retention across the atlas.',
)

# Preserve distinct source annotations. A parent count disambiguates source names
# differing only in letter case. Exact source spelling is recorded in Table 9.
SHORT = {
    'Biomass_Reaction': 'Biomass reaction',
    'Chlorocyclohexane and chlorobenzene degradation':'Chlorocyclohexane/chlorobenzene degradation',
    'Androgen and estrogen synthesis and metabolism':'Androgen/estrogen synthesis and metabolism',
    'Beta-Alanine metabolism':'β-Alanine metabolism (10 rxns)',
    'beta-Alanine metabolism':'β-Alanine metabolism (36 rxns)',
    'C5-Branched dibasic acid metabolism':'C5-branched dibasic acids (6 rxns)',
    'C5-branched dibasic acid metabolism':'C5-branched dibasic acids (4 rxns)',
    'Glycosaminoglycan biosynthesis - chondroitin sulfate / dermatan sulfate':'Chondroitin/dermatan sulfate biosynthesis',
    'Glycosaminoglycan biosynthesis - heparan sulfate / heparin':'Heparan sulfate/heparin biosynthesis',
    'Glycosphingolipid biosynthesis - ganglio series':'Ganglio-series glycosphingolipid biosynthesis',
    'Glycosphingolipid biosynthesis - globo and isoglobo series':'Globo/isoglobo glycosphingolipid biosynthesis',
    'Glycosphingolipid biosynthesis - lacto and neolacto series':'Lacto/neolacto glycosphingolipid biosynthesis',
    'Glycosylphosphatidylinositol (GPI)-anchor biosynthesis':'GPI-anchor biosynthesis',
    'Tropane, piperidine and pyridine alkaloid biosynthesis':'Tropane/piperidine/pyridine alkaloid synthesis',
    'Glycine, serine and threonine metabolism':'Gly/Ser/Thr metabolism',
    'Glycine, serine, alanine, and threonine metabolism':'Gly/Ser/Ala/Thr metabolism',
    'Ubiquinone and other terpenoid-quinone biosynthesis':'Ubiquinone/other terpenoid-quinone synthesis',
    'Stilbenoid, diarylheptanoid and gingerol biosynthesis':'Stilbenoid/diarylheptanoid/gingerol synthesis',
    'Phenylalanine, tyrosine and tryptophan biosynthesis':'Phe/Tyr/Trp biosynthesis',
    'Neomycin, kanamycin and gentamicin biosynthesis':'Neomycin/kanamycin/gentamicin biosynthesis',
    'Biosynthesis of various plant secondary metabolites':'Plant secondary metabolite biosynthesis',
    'Valine, leucine, and isoleucine metabolism':'Val/Leu/Ile metabolism',
    'Valine, leucine and isoleucine degradation':'Val/Leu/Ile degradation',
    'Valine, leucine and isoleucine biosynthesis':'Val/Leu/Ile biosynthesis',
}


def records(name):
    with (DATA/name).open(encoding='utf-8') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def write_tsv(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare():
    for target in LINKS:
        if not (DATA/target).is_file():
            raise FileNotFoundError(DATA/target)
    from publication_style import apply_publication_style
    apply_publication_style(font_family=FACE, extra_rc={
        'font.size':7, 'text.color':INK, 'pdf.fonttype':42,
        'svg.fonttype':'none', 'savefig.bbox':None, 'svg.hashsalt':'icow-pathway-atlas',
    })


def derive():
    ctx = sorted(records('contexts.tsv'), key=lambda r:int(r['number']))
    order = [r['output_prefix'] for r in ctx]
    assert len(set(order)) == 60 and [int(r['number']) for r in ctx] == list(range(1,61))
    with gzip.open(DATA/'accepted_exact_memberships.json.gz','rt') as f:
        snapshot = json.load(f)
    assert set(order) == set(snapshot['contexts'])
    parent_gene = sorted(set(snapshot['parent']['genes']))
    gene_set = {k:set(v['genes']) for k,v in snapshot['contexts'].items()}
    rxn_set = {k:set(v['reactions']) for k,v in snapshot['contexts'].items()}
    genes = np.array([[g in gene_set[c] for c in order] for g in parent_gene], dtype=bool)
    gene_counts = genes.sum(axis=1)
    assert len(parent_gene) == 2655 and np.count_nonzero(gene_counts == 0) == 35
    assert np.count_nonzero(gene_counts == 60) == 1755
    assert np.count_nonzero((gene_counts>0)&(gene_counts<60)) == 865
    ref_genes = {r['gene_id']:r for r in records('gene_prevalence.tsv')}
    assert set(ref_genes)==set(parent_gene)
    for i,g in enumerate(parent_gene):
        expected = {order[j] for j in np.flatnonzero(genes[i])}
        assert expected == set(filter(None, ref_genes[g]['output_prefixes'].split(';')))
    alphabetical = sorted(order)
    gidx = [order.index(c) for c in alphabetical]
    gene_link = linkage(pdist(genes[:,gidx].T,metric='jaccard'),method='average',optimal_ordering=True)
    assert [alphabetical[i] for i in leaves_list(gene_link)] == order
    source = records('pathway_reaction_memberships.tsv')
    pair_sets = defaultdict(set)
    for entry in source:
        pair_sets[entry['pathway']].add(entry['reaction_id'])
    assert sum(map(len,pair_sets.values())) == len(source) == 6237
    assert all(v <= set(snapshot['parent']['reactions']) for v in pair_sets.values())
    pp = sorted(pair_sets)
    denom = np.array([len(pair_sets[n]) for n in pp],dtype=int)
    counts = np.array([[len(rxn_set[c] & pair_sets[n]) for c in order] for n in pp],dtype=int)
    percent = counts / denom[:,None] * 100
    medians = np.median(percent,axis=1)
    delta = percent - medians[:,None]
    constant = np.ptp(counts,axis=1)==0
    assert delta.shape == (185,60) and constant.sum() == 22
    assert np.abs(delta).max()==100 and np.sum(np.abs(delta)>50)==83
    raw = records('reference_observations.tsv')
    assert len(raw)==11100 and len({(r['pathway'],r['output_prefix']) for r in raw})==11100
    ppos = dict(zip(pp,range(len(pp))))
    cpos = dict(zip(order,range(len(order))))
    for r in raw:
        i,j = ppos[r['pathway']],cpos[r['output_prefix']]
        assert int(r['parent_count']) == denom[i] and int(r['count']) == counts[i,j]
        assert max(abs(float(r['pct'])-percent[i,j]), abs(float(r['median_pct'])-medians[i]), abs(float(r['delta_pp'])-delta[i,j])) < 1e-10
    display_inputs = delta[:,gidx]
    sd = display_inputs.std(axis=1)
    sd[constant] = 1
    z = (display_inputs-display_inputs.mean(axis=1,keepdims=True))/sd[:,None]
    z[constant] = 0
    distances = pdist(z,metric='euclidean')
    # Identical profiles produce ties. The stored linkage fixes the orientation
    # used for Table 9 and the printed panels across SciPy/BLAS versions.
    tree = np.array([[float(row[key]) for key in
                      ('left','right','euclidean_distance','members')]
                     for row in records('pathway_linkage.tsv')])
    # Validate each published merge against the distances among all active
    # clusters. Weighted means implement average linkage, including ties.
    n = len(pp)
    pairwise = np.full((2*n-1, 2*n-1), np.inf)
    pairwise[:n,:n] = squareform(distances)
    np.fill_diagonal(pairwise, np.inf)
    sizes = np.ones(2*n-1, dtype=int)
    for offset, (a, b, height, members) in enumerate(tree):
        a, b, merged = int(a), int(b), n+offset
        np.testing.assert_allclose([pairwise[a,b], pairwise.min()], height,
                                   rtol=1e-9, atol=1e-9)
        sizes[merged] = sizes[a] + sizes[b]
        assert sizes[merged] == members
        combined = (sizes[a]*pairwise[a] + sizes[b]*pairwise[b]) / sizes[merged]
        pairwise[merged,:] = pairwise[:,merged] = combined
        pairwise[[a,b],:] = np.inf
        pairwise[:,[a,b]] = np.inf
        pairwise[merged,merged] = np.inf
    seq = leaves_list(tree)
    assert [pp[i] for i in seq] == [row['subsystem'] for row in records('pathway_order.tsv')]
    bounds = [0,47,93,139,185]
    for f in range(4):
        assert len(seq[bounds[f]:bounds[f+1]]) == [47,46,46,46][f]
    assert len(set(SHORT.get(n,n) for n in pp)) == 185
    check = {
        'contexts':len(ctx),'pathways':len(pp),'observations':len(raw),'gene_entries':len(parent_gene),
        'present_in_all':int((gene_counts==60).sum()),'present_in_none':int((gene_counts==0).sum()),
        'constant_profiles':int(constant.sum()),'beyond_main_scale':int((np.abs(delta)>50).sum()),
        'color_range_pp':[float(delta.min()), float(delta.max())],
        'gene_order':'Average linkage, Jaccard, optimal leaf ordering. Initial context identifiers sorted.',
        'pathway_order':'Average linkage, Euclidean on standardized November retention deviations with alphabetical context input and sorted case-sensitive subsystem labels. Zero-variance profiles set to zero. Canonical dendrogram leaf order.',
        'group_sizes':[47,46,46,46],'records_verified_against_final_figure6':True,
        'input_sha256':{k:digest(DATA/k) for k in sorted(LINKS)},
    }
    (DATA/'verification.json').write_text(json.dumps(check,indent=2)+'\n')
    write_tsv(DATA/'pathway_linkage.tsv',['left','right','euclidean_distance','members'],tree.tolist())
    plotorder = [[k+1,1+sum(k>=b for b in bounds[1:-1]),pp[i],SHORT.get(pp[i],pp[i]),int(denom[i]),float(medians[i]),bool(constant[i])] for k,i in enumerate(seq)]
    write_tsv(DATA/'pathway_order.tsv',['atlas_position','supplementary_figure','subsystem','plot_label','parent_reactions','median_percent','constant_across_contexts'],plotorder)
    return ctx, parent_gene, genes, pp, denom, counts, percent, medians, delta, seq, bounds, plotorder, pair_sets


def caption_text(fig_no, start, stop, ctx, pp, counts, denom, indices):
    context_index = {r['display_name']: j for j, r in enumerate(ctx)}
    sheet_names = {pp[i] for i in indices}

    def retained(pathway, context):
        assert pathway in sheet_names
        return counts[pp.index(pathway), context_index[context]]

    def parent_count(pathway):
        return denom[pp.index(pathway)]

    if fig_no == 1:
        name = 'Drug metabolism'
        example = (f'The liver model retains {retained(name, "Liver")} of the '
                   f'{parent_count(name)} drug-metabolism reactions and the brain model retains '
                   f'{retained(name, "Brain")}.')
    elif fig_no == 2:
        name = 'Bile acid synthesis'
        example = (f'Of {parent_count(name)} bile-acid synthesis reactions in iCow, the liver model '
                   f'retains {retained(name, "Liver")}, the duodenum model {retained(name, "Duodenum")} '
                   f'and the ileum model {retained(name, "Ileum")}.')
    elif fig_no == 3:
        el, de = 'Fatty acid elongation', 'Fatty acid degradation'
        example = (f'The muscle model retains {retained(el, "Muscle")} of {parent_count(el)} elongation '
                   f'reactions and {retained(de, "Muscle")} of {parent_count(de)} degradation reactions. '
                   f'The corresponding brain counts are {retained(el, "Brain")} and {retained(de, "Brain")}.')
    else:
        atp, b12 = 'ATP Maintenance', 'Vitamin B12 metabolism'
        assert {atp, b12} <= sheet_names
        assert parent_count(atp) == 1
        assert parent_count(b12) == 1 and np.all(counts[pp.index(atp)] == 1) and np.all(counts[pp.index(b12)] == 0)
        fixed = [start+i for i, pathway in enumerate(indices) if np.ptp(counts[pathway]) == 0]
        assert fixed == list(range(161, 183))
        example = ('The 22 subsystems at positions 161–182 have constant retention. All models contain '
                   'the ATP maintenance reaction and none contains the single reaction annotated to vitamin B12 metabolism.')
    return (f'Columns {start}–{stop} of 185. {example} '
            'Bars show median retention across 60 models. Cells show the percentage of distinct parent '
            'subsystem reactions retained, minus that median. White marks the median. Rows follow the '
            'gene-content order and group colours of Figure 6. Columns follow average-linkage clustering '
            'of standardized retention profiles (Euclidean distance). Subsystems overlap. ESC, embryonic '
            'stem cells. MDBK, Madin–Darby bovine kidney cells. PBMC, peripheral blood mononuclear cells. '
            'Supplementary Table 9 gives counts, absolute percentages and full subsystem names.')


def make_plot(*, ctx, pp, counts, denom, medians, delta, indices, fig_no, start, stop):
    fig = plt.figure(figsize=(WIDTH/25.4, HEIGHT/25.4), facecolor='white')
    n = len(indices)
    cell_width = (WIDTH-GUTTER-RIGHT)/47
    span = cell_width*n
    row_pitch = (LAST-FIRST)/len(ctx)

    def write(x, y, text, **kwargs):
        return fig.text(x/WIDTH, 1-y/HEIGHT, text, fontsize=kwargs.pop('fontsize', 7),
                        fontfamily=FACE, **kwargs)

    def axes(x, top, width, height):
        return fig.add_axes([x/WIDTH, 1-(top+height)/HEIGHT, width/WIDTH, height/HEIGHT])

    def swatch(x, y, width, height, color):
        fig.add_artist(plt.Rectangle((x/WIDTH, 1-(y+height)/HEIGHT), width/WIDTH,
                                     height/HEIGHT, transform=fig.transFigure, facecolor=color,
                                     edgecolor='none', clip_on=False))

    # The color scale, cell sizes and left margin are identical on the four sheets.
    matrix = axes(GUTTER, FIRST, span, LAST-FIRST)
    cells = matrix.pcolormesh(np.arange(n+1), np.arange(len(ctx)+1), delta[indices].T,
                              shading='flat', edgecolors='face', linewidth=.03,
                              cmap=CMAP, vmin=-100, vmax=100, antialiased=False,
                              rasterized=False)
    matrix.set(xlim=(0,n), ylim=(len(ctx),0))
    matrix.axis('off')
    for k in range(10,len(ctx),10):
        matrix.plot([0,n], [k,k], lw=.25, color='#D1D3D3', solid_capstyle='butt')
    for k in range(10,n,10):
        matrix.plot([k,k], [0,len(ctx)], lw=.25, color='#D1D3D3', solid_capstyle='butt')
    matrix.add_patch(plt.Rectangle((0,0), n, len(ctx), fill=False, lw=.35,
                                   edgecolor='#B9BFC3', clip_on=False))
    assert np.array_equal(cells.get_array().reshape(len(ctx),n), delta[indices].T)
    assert cells.get_clim() == (-100,100)

    ctx_text, path_text = [], []
    for j,r in enumerate(ctx):
        y = FIRST+j*row_pitch
        swatch(GUTTER-2.4, y+.15, 1.65, row_pitch-.3, GROUPS[r['display_group']][1])
        ctx_text.append(write(GUTTER-3.4, y+row_pitch/2, r['display_name'], ha='right', va='center'))
    for k,i in enumerate(indices):
        label = SHORT.get(pp[i],pp[i])
        path_text.append(write(GUTTER+cell_width*(k+.5), 48.5, label, fontsize=PATH_FONT,
                               rotation=90, ha='left', va='center', rotation_mode='anchor'))

    # Keeping the absolute baseline adjacent to its column makes a neutral cell
    # interpretable even when all context models lack or retain that reaction.
    base_top, base_h = 49.15, 3.95
    baseline = axes(GUTTER, base_top, span, base_h)
    baseline.set(xlim=(0,n), ylim=(0,100))
    baseline.axis('off')
    baseline.plot([0,n],[100,100], color='#CFD1D1', lw=.28, solid_capstyle='butt', clip_on=False)
    baseline.plot([0,n],[0,0], color='#A3A6A6', lw=.32, solid_capstyle='butt', clip_on=False)
    bars = baseline.bar(np.arange(n)+.5, medians[indices], width=.74,
                        color='#6A6E70', linewidth=0, zorder=3)
    assert np.array_equal([r.get_height() for r in bars], medians[indices])
    write(GUTTER-8.4,base_top+base_h/2,'Median retention (%)',fontsize=6.6,ha='right',va='center')
    write(GUTTER-.75,base_top,'100',fontsize=5.8,ha='right',va='center')
    write(GUTTER-.75,base_top+base_h,'0',fontsize=5.8,ha='right',va='center')

    left = 1.6
    write(left,3.0,'Context group',fontsize=7,fontweight='bold',ha='left',va='center')
    for k,(label,color) in enumerate(GROUPS.values()):
        y = 7.0+k*3.5
        swatch(left,y-.8,1.65,1.65,color)
        write(left+2.7,y,label,fontsize=6.35,ha='left',va='center')

    key_x, key_w = 2.05, 27.4
    write(left,31.3,'Difference from median',fontsize=7,fontweight='bold',ha='left',va='center')
    write(left,34.65,'(percentage points)',fontsize=6.6,ha='left',va='center')
    key = axes(key_x,38,key_w,1.85)
    edges = np.linspace(-100,100,129)
    key.pcolormesh(edges,[0,1],[(edges[:-1]+edges[1:])/2],cmap=CMAP,vmin=-100,vmax=100,
                   edgecolors='face',linewidth=.02,rasterized=False)
    key.axis('off')
    for x,txt,align in [(key_x,'−100','left'),(key_x+key_w/2,'0','center'),(key_x+key_w,'+100','right')]:
        write(x,40.9,txt,fontsize=6.4,ha=align,va='top')

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    extents = {t:t.get_window_extent(renderer) for t in fig.texts}
    outside = [t.get_text() for t,q in extents.items() if q.x0<0 or q.x1>fig.bbox.width or q.y0<0 or q.y1>fig.bbox.height]
    if outside:
        raise ValueError(f'Labels outside the figure: {outside}')
    ctxboxes, pathboxes = [[extents[t] for t in texts] for texts in (ctx_text, path_text)]
    assert all(a.y0>b.y1 for a,b in zip(ctxboxes,ctxboxes[1:])), 'Overlapping context names'
    assert all(a.x1<b.x0 for a,b in zip(pathboxes,pathboxes[1:])), 'Overlapping subsystem names'
    assert min(b.y0 for b in pathboxes) > baseline.bbox.y1, 'Pathway header touches the baseline panel'

    path = OUT/'figures'/f'SF{fig_no}'
    for ext in ('pdf','svg','png'):
        fig.savefig(path.with_suffix('.'+ext),dpi=450,facecolor='white')
    plt.close(fig)
    legend = caption_text(fig_no,start,stop,ctx,pp,counts,denom,indices)
    assert len(legend.split()) < 150
    (OUT/'captions'/f'SF{fig_no}.txt').write_text(TITLES[fig_no-1]+'\n'+legend+'\n',encoding='utf-8')


def make_spec(dest,ctx,parent_gene,genes,pp,denom,counts,percent,medians,delta,seq,plotorder, memberships):
    names = [r['display_name'] for r in ctx]
    sheets=[]
    def sheet(name,desc,columns,rows,*,formats=None,widths=None):
        sheets.append(dict(name=name,description=desc,columns=columns,rows=rows,
                           formats=formats or {},widths=widths or {},
                           source='November 30 CPLEX release. Source tables and SHA-256 hashes in data/pathway_atlas/.'))
    curveheader=['Subsystem','Parent reactions','Median retention',*names]
    pathwidth={'Subsystem':480,'Parent reactions':115,'Median retention':125}
    widths={**pathwidth,**{n:max(90,8*len(n)+26) for n in names}}
    for name,desc,m,fmt in [
        ('Retained reactions','Distinct retained parent reaction identifiers, one subsystem per row and one context per column.',counts,'#,##0'),
        ('Absolute retention','Retained reaction count divided by the parent subsystem count.',percent/100,'0.0%'),
        ('Median deviations','Absolute retention minus the 60-context median, expressed in percentage points.',delta,'0.0;-0.0;0.0')]:
        data=[[pp[i],int(denom[i]),float(medians[i]/100),*m[i].tolist()] for i in seq]
        sheet(name,desc,curveheader,data,formats={'Parent reactions':'#,##0','Median retention':'0.0%',**{n:fmt for n in names}},widths=widths)
    sheet('Subsystem order','Complete pathway names, labels used in the figures and position in the clustered atlas.',
        ['Position','Supplementary figure','Subsystem','Figure label','Parent reactions','Median retention','Constant profile'],
        [[a,b,c,d,e,f/100,'Yes' if g else 'No'] for a,b,c,d,e,f,g in plotorder],
        widths={'Position':75,'Supplementary figure':140,'Subsystem':480,'Figure label':325,'Parent reactions':125,'Median retention':130,'Constant profile':115},
        formats={'Median retention':'0.0%'})
    sheet('Context order','Horizontal context labels and the stable identifiers used in the release.',
          ['Position','Context','Identifier','Display group'],[[int(r['number']),r['display_name'],r['output_prefix'],r['display_group']] for r in ctx],
          widths={'Position':70,'Context':230,'Identifier':256,'Display group':280})
    sheet('Subsystem reactions','Each row links a distinct reaction identifier to one exact parent subsystem annotation.',
          ['Subsystem','Reaction ID'],[[pp[i],rx] for i in seq for rx in sorted(memberships[pp[i]])],
          widths={'Subsystem':480,'Reaction ID':175})
    gene_counts=genes.sum(axis=1)
    sheet('Gene prevalence','All 2,655 parent entries. Context prevalence counts accepted models containing the exact gene entry. The 60 context columns encode presence (1) and absence (0).',
          ['Model gene entry','Contexts present','Context prevalence',*names],
          [[g,int(gene_counts[i]),float(gene_counts[i]/60),*genes[i].astype(int).tolist()] for i,g in enumerate(parent_gene)],
          formats={'Context prevalence':'0.0%','Model gene entry':'@'},
          widths={'Model gene entry':190,'Contexts present':125,'Context prevalence':140,**{n:max(90,len(n)*8+26) for n in names}})
    spec={'title':'Supplementary Table 9. Atlas gene membership and subsystem retention',
          'caption':'Exact inventories from the 60 accepted CPLEX models and the iCowV25 parent. Subsystem percentages use unique reaction identifiers within each annotation. The median is calculated across all 60 contexts. The four atlas pages and the first three worksheets use the same clustered order. Rows with constant retention are retained. Parent reaction membership may overlap between subsystems. Gene entries retain their original accession identifiers.', 'sheets':sheets}
    dest.write_text(json.dumps(spec,ensure_ascii=False,allow_nan=False),encoding='utf-8')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workbook-spec',type=Path)
    args=p.parse_args()
    for folder in ('figures','captions','tables'):
        (OUT/folder).mkdir(parents=True,exist_ok=True)
    prepare()
    ctx, gn, g, pathways, den, cnt, pc, med, da, ix, bounds, po, memberships=derive()
    for f in range(4):
        first,last=bounds[f:f+2]
        make_plot(ctx=ctx, pp=pathways, counts=cnt, denom=den, medians=med, delta=da,
                  indices=ix[first:last], fig_no=f+1, start=first+1, stop=last)
    if args.workbook_spec:
        make_spec(args.workbook_spec,ctx,gn,g,pathways,den,cnt,pc,med,da,ix,po,memberships)
