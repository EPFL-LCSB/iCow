"""Shared publication canvas, measured in mm from the upper-left corner."""
from pathlib import Path
import csv
import json
import os


import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from publication_style import apply_publication_style

ROOT = Path(__file__).resolve().parents[1]
INK = '#282B2E'
METRICS = ('reactions','metabolites','genes')
COLORS = dict(zip(METRICS,('#3F739F','#6B737B','#5C8D83')))
LABELS = dict(zip(METRICS,('Reactions','Metabolite entries','Model gene entries')))
GROUPS = ('Neural and pituitary','Digestive, liver and kidney','Blood and immune',
          'Reproductive and developmental','Muscle and heart','Other contexts')
CLASS_COLORS = {'biochemical':'#345F82','transport':'#739EBD','boundary':'#C6D9E5'}
DENOMS = dict(zip(METRICS,(10919,7432,2655)))


def style():
    apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'], extra_rc={
        'font.size':7, 'axes.labelsize':7, 'axes.titlesize':7,
        'xtick.labelsize':7, 'ytick.labelsize':7,
        'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none',
        'svg.hashsalt':'icow-stories-20261203', 'savefig.bbox':None,
        'axes.linewidth':.5, 'text.color':INK})


def read_rows():
    with (ROOT/'source_data/context_metrics.tsv').open(newline='') as handle:
        rows = list(csv.DictReader(handle,delimiter='\t'))
    for row in rows:
        for key in ('group_order','global_rank','grouped_rank',*METRICS,
                    'biochemical','transport','boundary','n_libraries'):
            if key in row:
                row[key] = int(row[key])
        for m in METRICS:
            row[m+'_pct'] = float(row[m+'_pct'])
    assert len(rows)==60 and len({r['output_prefix'] for r in rows})==60
    return rows


def read_orderings():
    return json.loads((ROOT/'source_data/orderings.json').read_text())


class Canvas:
    def __init__(self,stem,height=225):
        self.stem,self.height = stem,height
        self.fig = plt.figure(figsize=(180/25.4,height/25.4),dpi=150)
        self.ax = self.fig.add_axes([0,0,1,1])
        self.ax.set(xlim=(0,180),ylim=(height,0))
        self.ax.set_axis_off()
        self.texts,self.data_marks,self.axes = [],[],[]

    def text(self,x,y,value,*,size=7,color=INK,ha='left',va='center',weight='normal',
             rotation=0,gid=None,check=True,**kwargs):
        t = self.ax.text(x,y,str(value),fontsize=size,color=color,ha=ha,va=va,
                         fontweight=weight,rotation=rotation,linespacing=1.07,
                         clip_on=False,gid=gid,**kwargs)
        if check:
            self.texts.append(t)
        return t

    def line(self,xs,ys,color=INK,lw=.5,gid=None,zorder=1,ls='-'):
        return self.ax.plot(xs,ys,color=color,lw=lw,clip_on=False,
                            solid_capstyle='butt',gid=gid,zorder=zorder,linestyle=ls)[0]

    def rect(self,x,y,width,height,color,gid=None,**kwargs):
        patch=Rectangle((x,y),width,height,fc=color,ec='none',gid=gid,zorder=2,**kwargs)
        self.ax.add_patch(patch)
        return patch

    def point(self,x,y,color,size=2.6,marker='o',gid=None,zorder=3):
        return self.ax.plot([x],[y],linestyle='none',marker=marker,markersize=size,
                            markerfacecolor=color,markeredgewidth=0,clip_on=False,
                            gid=gid,zorder=zorder)[0]

    def panel(self,x,y,letter):
        return self.text(x,y+1.5,letter,size=8,weight='bold',gid='panel_'+letter)

    def xaxis(self,x,y,width,minimum,maximum,ticks,label=None,formatter=None):
        self.axes.append({'x_mm':x,'y_mm':y,'width_mm':width,'min':minimum,
                          'max':maximum,'ticks':list(ticks),'label':label})
        self.line([x,x+width],[y,y])
        for value in ticks:
            xx=x+width*(value-minimum)/(maximum-minimum)
            self.line([xx,xx],[y,y+.8],lw=.45)
            val=formatter(value) if formatter else f'{value:,}'
            self.text(xx,y+2.65,val,ha='center')
        if label:
            self.text(x+width/2,y+6.65,label,ha='center')

    def matrix(self,x,y,width,height,values,gid):
        values=np.asarray(values)
        mesh=self.ax.pcolormesh(np.linspace(x,x+width,values.shape[1]+1),
                               np.linspace(y,y+height,values.shape[0]+1),values,
                               cmap='Blues',vmin=0,vmax=1,shading='flat',
                               rasterized=False,edgecolors='face',linewidth=.4,
                               antialiased=False,
                               gid=gid,zorder=2)
        self.axes.append({'kind':'matrix','gid':gid,'x_mm':x,'y_mm':y,
                          'width_mm':width,'height_mm':height,'shape':list(values.shape),
                          'vmin':0,'vmax':1,'cmap':'Blues'})
        return mesh

    def colorbar(self,x,y,width=45,height=2):
        self.matrix(x,y,width,height,np.linspace(0,1,128).reshape(1,-1),'similarity_colour_key')
        for value in (0,.5,1):
            xx=x+value*width
            self.line([xx,xx],[y+height,y+height+.7],lw=.4)
            self.text(xx,y+height+2.2,f'{value:g}',ha='center')
        self.text(x+width/2,y-2.5,'Jaccard similarity',ha='center')

    def save(self):
        self.fig.canvas.draw()
        renderer=self.fig.canvas.get_renderer()
        boxes=[]
        for t in self.texts:
            b=t.get_window_extent(renderer)
            xy=self.ax.transData.inverted().transform([[b.x0,b.y0],[b.x1,b.y1]])
            boxes.append({'text':t.get_text(),'font_size_pt':t.get_fontsize(),
                          'x0_mm':float(xy[0,0]),'x1_mm':float(xy[1,0]),
                          'y0_mm':float(xy[1,1]),'y1_mm':float(xy[0,1]),'gid':t.get_gid()})
        outside=[b for b in boxes if b['x0_mm']<0 or b['x1_mm']>180 or
                 b['y0_mm']<0 or b['y1_mm']>self.height]
        collisions=[]
        for i,a in enumerate(boxes):
            for b in boxes[i+1:]:
                dx=min(a['x1_mm'],b['x1_mm'])-max(a['x0_mm'],b['x0_mm'])
                dy=min(a['y1_mm'],b['y1_mm'])-max(a['y0_mm'],b['y0_mm'])
                if dx>.12 and dy>.12:
                    collisions.append([a['text'],b['text'],round(dx,3),round(dy,3)])
        qa={'name':self.stem,'canvas_mm':[180,self.height],'outside_canvas':outside,
            'text_collisions':collisions,'text_boxes':boxes,'data_marks':self.data_marks,
            'axes':self.axes}
        (ROOT/'qa'/f'{self.stem}_layout.json').write_text(json.dumps(qa,indent=2)+'\n')
        for ext in ('pdf','svg','png'):
            metadata={'Creator':'iCow Figure 5 reproducible review code'} if ext=='pdf' else None
            self.fig.savefig(ROOT/'previews'/f'{self.stem}.{ext}',dpi=450,facecolor='white',
                             bbox_inches=None,metadata=metadata)
        plt.close(self.fig)
        return qa
