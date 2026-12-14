#!/usr/bin/env python3
"""Rebuild the accepted final Figure 3, preserving round-4 plot geometry."""
from pathlib import Path
import json
from matplotlib.patches import Rectangle
import base_layout as b

ROOT = Path(__file__).resolve().parent.parent
BLUE = '#3F739F'
GREY = '#60676E'
TEAL = '#5C8D83'
COLORS = {'iCowV25': BLUE, 'BtaSBML2986': GREY, 'Recon3D': TEAL}
PALE = {'iCowV25': '#D8E4ED', 'BtaSBML2986': '#E0E3E5'}
ORDER = ['iCowV25', 'BtaSBML2986', 'Recon3D']


def bar(c, x, baseline, width, value, scale, height, color, gid, edge=None):
    hh = value / scale * height
    c.ax.add_patch(Rectangle((x-width/2, baseline-hh), width, hh,
                            facecolor=color, edgecolor=edge or 'none', lw=.4, gid=gid))
    return baseline-hh


def yaxis(c, x, baseline, width, height, maximum, ticks, label, label_x):
    c.line([x,x],[baseline-height,baseline],b.INK,.55)
    c.line([x,x+width],[baseline,baseline],b.INK,.55)
    for value in ticks:
        yy=baseline-height*value/maximum
        c.line([x-.8,x],[yy,yy],b.INK,.5)
        c.text(x-1.7,yy,f'{value:,}',ha='right')
    t=c.text(label_x,baseline-height/2,label,ha='center')
    t.set_rotation(90)


def model_key(c, y):
    for model,x in [('iCowV25',36),('BtaSBML2986',66),('Recon3D',130)]:
        c.ax.add_patch(Rectangle((x,y-1),2.5,2,fc=COLORS[model],ec='none'))
        label=b.MODELS[model][2]+(' (reported)' if model=='BtaSBML2986' else '')
        c.text(x+4,y,label)


def task_panel(c, records):
    c.panel((5,5,170,54),'a')
    b.task_key(c,(5,5,170,54))
    px,pw,ay=50,121,48.4
    c.xaxis(px,ay,pw,90,[0,20,40,60,80],'Task definitions',label_y=55.1)
    for i,row in enumerate(records):
        yy=15.5+4.1*i
        c.text(12,yy,b.DOMAIN_LABELS[row['domain']])
        running=0
        for field,col in [('essential_tasks',b.ESSENTIAL),('cellfie_tasks',b.CELLFIE)]:
            n=int(row[field])
            if n:
                c.ax.add_patch(Rectangle((px+pw*running/90,yy-1.45),pw*n/90,2.9,
                                        fc=col,ec='white',lw=.3,
                                        gid=f'task_domain_{i}_{field}'))
            running+=n
        c.text(px+pw*running/90+1.6,yy,str(running))
    c.text(12,55.1,'Safeguards: 19/19 blocked')


def memote_columns(c, records):
    c.panel((5,63,170,56),'b')
    model_key(c,66.5)
    axis_x,base,ph=20,109.5,36
    yaxis(c,axis_x,base,154,ph,100,[0,25,50,75,100],'MEMOTE score (%)',8)
    values={(r['model'],r['metric']):float(r['score_percent']) for r in records}
    metrics=['Overall','Consistency','Metabolite annotation','Reaction annotation',
             'Gene annotation','SBO annotation']
    centers=[35,65,89,113,137,161]
    for metric,cx in zip(metrics,centers):
        for model,offset in zip(ORDER,[-5.6,0,5.6]):
            value=values[model,metric]
            bar(c,cx+offset,base,4.8,value,100,ph,COLORS[model],
                f'memote_{model}_{metric.replace(" ","_")}')
        label=metric.replace(' annotation','\nannotation')
        c.text(cx,base+5.4,label,ha='center')


def gpr_panels(c, records):
    c.panel((5,123,170,57),'c')
    lookup={(r['model'],r['reaction_class']):r for r in records}
    # Two coloured squares describe the same association status in the two models.
    for xx,col in [(26,BLUE),(28,GREY)]:
        c.ax.add_patch(Rectangle((xx,125.7),1.8,1.8,fc=col,ec='none'))
    c.text(31,126.6,'With GPR')
    c.ax.add_patch(Rectangle((56,125.7),3,1.8,fc='#DDE3E8',ec='none'))
    c.text(61,126.6,'Without GPR')

    base,ph=171,36
    yaxis(c,20,base,57,ph,15000,[0,5000,10000,15000],'Reactions',7.2)
    for model,cx in [('iCowV25',36),('BtaSBML2986',63)]:
        row=lookup[model,'all'];total=int(row['total_reactions']);present=int(row['with_gpr'])
        top=bar(c,cx,base,18,total,15000,ph,PALE[model],f'{model}_all_total',edge=COLORS[model])
        bar(c,cx,base,18,present,15000,ph,COLORS[model],f'{model}_all_with_gpr')
        c.text(cx,top-2.2,f'{total:,}',ha='center')
        center=base-ph*present/15000/2
        c.text(cx,center,f'{present:,}\n{100*present/total:.1f}%',ha='center',color='white')
        c.text(cx,base+4.5,b.MODELS[model][2],ha='center')

    yaxis(c,99,base,74,ph,100,[0,25,50,75,100],'GPR-associated reactions (%)',86.5)
    for cl,cx,label in [('biochemical',113,'Biochemical'),('transport',157,'Transport')]:
        for model,offset in [('iCowV25',-7.5),('BtaSBML2986',7.5)]:
            row=lookup[model,cl];n=int(row['with_gpr']);total=int(row['total_reactions'])
            value=100*n/total; xx=cx+offset
            top=bar(c,xx,base,9,value,100,ph,COLORS[model],f'{model}_{cl}_percentage')
            c.text(xx,top-2.1,f'{value:.1f}',ha='center')
            c.text(xx,base+3.2,f'n={total:,}',ha='center')
        c.text(cx,base+7.6,label,ha='center')


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT/'qa').mkdir(parents=True, exist_ok=True)
    b.apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'],extra_rc={
        'font.size':7,'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':None,
        'svg.hashsalt':'icow-figure3-round4'})
    c=b.Canvas('Figure3_final')
    task_panel(c,b.rows('task_domain_counts.tsv'))
    memote_columns(c,b.rows('memote_scores.tsv'))
    gpr_panels(c,b.rows('gpr_class_counts.tsv'))
    qa=c.save(ROOT)
    print(json.dumps({k:v for k,v in qa.items() if k!='text_boxes'},indent=2))


if __name__=='__main__':
    main()
