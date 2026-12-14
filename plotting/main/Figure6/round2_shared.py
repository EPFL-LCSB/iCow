"""Shared exact gene displays, contrast scale and biological display labels."""
import json
import math
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from common import ROOT, BLUE, INK, GROUPS

CONTRAST_CMAP=LinearSegmentedColormap.from_list('icow_median_contrast',
    ['#A45C60','#F7F7F5','#3F739F'],N=1024)
GROUP_COLORS=dict(zip(GROUPS,['#4D7DA3','#D29A57','#638D72','#8E76A4','#A96B72','#A7AAAC']))
GROUP_SHORT=dict(zip(GROUPS,['Neural / pituitary','Digestive / liver / kidney','Blood / immune',
                           'Reproductive / developmental','Muscle / heart','Other contexts']))
SHORT_LABELS={'P01':'Fatty-acid elong.','P02':'Fatty-acid degrad.','P03':'Eicosanoids',
    'P04':'Arachidonic acid','P05':'Glycosphingolipid','P06':'Bile-acid synth.',
    'P07':'Drug metabolism','P08':'Starch / sucrose','P09':'Gly/Ser/Ala/Thr',
    'P10':'Nitrogen metab.','P11':'Lysine degrad.','P12':'Taurine/hypotaur.'}


def read_review_data():
    return json.loads((ROOT/'source_data/figure_data.json').read_text())


def symlog(value):
    return value*(10/9) if value<=1 else 10/9+math.log10(value)


def draw_gene_panel(canvas,kind='spectrum',full_size=False):
    """Same compact region for every candidate; all coordinate transforms explicit."""
    data=read_review_data()
    if full_size:
        x,y,width,height=16.0,17.0,158.0,47.0
        label_y,header_y,x_tick_y,x_label_y=7.6,8.0,67.0,73.0
    else:
        x,y,width,height=15.5,12.5,40.8,20.0
        label_y,header_y,x_tick_y,x_label_y=8.0,8.0,35.0,38.0
    canvas.panel(5,5,'a')
    label='Gene entries\n(symlog)' if kind=='spectrum' else 'Gene entries (%)'
    canvas.text(x,label_y,label,gid='gene_axis_label')
    canvas.text(x+width,header_y,'1,755 shared\n67.0% of union',ha='right',gid='shared_gene_annotation')
    ymax=2200 if kind=='spectrum' else 100
    y_for=(lambda count:y+height*(1-symlog(count)/symlog(ymax))) if kind=='spectrum' else \
          (lambda pct:y+height*(1-pct/100))
    xmin,xmax=(.5,60.5) if kind=='spectrum' else (1,60)
    x_for=lambda n:x+width*(n-xmin)/(xmax-xmin)
    canvas.line([x,x],[y,y+height],lw=.45,gid='gene_yaxis')
    canvas.line([x,x+width],[y+height,y+height],lw=.45,gid='gene_xaxis')
    yticks=[0,1,10,100,1000] if kind=='spectrum' else [0,50,100]
    for tick in yticks:
        yy=y_for(tick)
        if tick not in (0,):
            canvas.line([x,x+width],[yy,yy],color='#E1E5E8',lw=.3,gid=f'gene_grid_{tick}')
        canvas.line([x-.65,x],[yy,yy],lw=.4)
        canvas.text(x-1.5,yy,f'{tick:,}',ha='right',gid=f'gene_ytick_{tick}')
    for tick in [1,20,40,60]:
        xx=x_for(tick)
        canvas.line([xx,xx],[y+height,y+height+.65],lw=.4)
        canvas.text(xx,x_tick_y,str(tick),ha='center',gid=f'gene_xtick_{tick}')
    canvas.text(x+width/2,x_label_y,'Contexts per gene' if kind=='spectrum' else 'Minimum contexts',
                ha='center',gid='gene_xaxis_label')
    bounds={'plot_x_mm':x,'plot_y_mm':y,'plot_width_mm':width,'plot_height_mm':height}
    if kind=='spectrum':
        for row in data['gene_spectrum']:
            n,count=row['n_contexts'],row['gene_entries']
            if n==0: continue
            barwidth=width/60*.78
            xx=x_for(n)-barwidth/2; yy=y_for(count); hh=y+height-yy
            gid=f'gene_frequency_{n}'
            canvas.rect(xx,yy,barwidth,hh,BLUE if n==60 else '#A7AEB5',gid=gid)
            canvas.data_marks.append(dict(kind='gene_frequency_bar',gid=gid,n_contexts=n,count=count,
                x_mm=xx,y_mm=yy,width_mm=barwidth,height_mm=hh,**bounds))
        canvas.axes.append(dict(kind='gene_frequency',scale='symlog',base=10,linthresh=1,linscale=1,
            xmin=xmin,xmax=xmax,ymin=0,ymax=ymax,**bounds))
    else:
        rows=data['gene_survival']; xs=[x_for(1)];ys=[y_for(rows[0]['pct'])]
        for row in rows[1:]:
            xx=x_for(row['n_contexts']);xs.extend([xx,xx]);ys.extend([ys[-1],y_for(row['pct'])])
        canvas.line(xs,ys,color=BLUE,lw=.9,gid='gene_survival_curve',zorder=4)
        canvas.point(xs[-1],ys[-1],BLUE,size=2.6,gid='gene_survival_endpoint')
        for row in rows:
            canvas.data_marks.append(dict(kind='gene_survival_point',n_contexts=row['n_contexts'],
                count=row['gene_entries'],denominator=2620,pct=row['pct'],
                x_mm=x_for(row['n_contexts']),y_mm=y_for(row['pct']),**bounds))
        canvas.data_marks.append(dict(kind='gene_survival_curve',gid='gene_survival_curve',
            xs_mm=xs,ys_mm=ys,step='post',**bounds))
        canvas.axes.append(dict(kind='gene_survival',scale='linear',xmin=1,xmax=60,ymin=0,ymax=100,**bounds))


def draw_contrast_key(canvas,x,y,width=55,height=1.6,label=True):
    """A common unsaturated -50..50 percentage-point scale."""
    # PDF/SVG vector shading avoids white seams between hundreds of narrow tiles.
    values=np.array([[-50.,0.,50.],[-50.,0.,50.]])
    canvas.ax.pcolormesh([x,x+width/2,x+width],[y,y+height],values,cmap=CONTRAST_CMAP,
        vmin=-50,vmax=50,shading='gouraud',edgecolors='none',antialiased=False,
        rasterized=False,gid='contrast_colour_key',zorder=2)
    for val in [-50,-25,0,25,50]:
        xx=x+width*(val+50)/100
        canvas.line([xx,xx],[y+height,y+height+.5],lw=.35)
        canvas.text(xx,y+height+1.9,f'{val:+d}' if val else '0',ha='center',gid=f'contrast_tick_{val}')
    if label:
        canvas.text(x+width/2,y-2.1,'Deviation from pathway median (pp)',ha='center',gid='contrast_key_label')
    canvas.axes.append({'kind':'contrast_key','minimum':-50,'maximum':50,'x_mm':x,'y_mm':y,
                        'width_mm':width,'height_mm':height,'colormap':'icow_median_contrast'})
