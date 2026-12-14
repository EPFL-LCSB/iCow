"""Shared publication canvas, measured in mm from the upper-left corner."""
from pathlib import Path
import csv
import json
import os


import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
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
BLUE = '#3F739F'
POINT_GREY = '#B7BDC3'
EXAMPLE_MARKERS = {'brain':'o','pituitary':'s','liver':'^','muscle':'D'}
EXAMPLE_NAMES = {'brain':'Brain','pituitary':'Pituitary','liver':'Liver','muscle':'Muscle'}
RETENTION_CMAP = LinearSegmentedColormap.from_list(
    'icow_retention',['#F7F9FC','#D9E5ED','#88ABC5','#3F739F','#244F72'])


def style():
    apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'], extra_rc={
        'font.size':7, 'axes.labelsize':7, 'axes.titlesize':7,
        'xtick.labelsize':7, 'ytick.labelsize':7,
        'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none',
        'svg.hashsalt':'icow-figure6-round2-20261203', 'savefig.bbox':None,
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


def read_plot_data():
    return json.loads((ROOT/'source_data/plot_data.json').read_text())


def gene_strip(canvas, y=10, x=42, width=131):
    """A three-mm strip using the observed atlas gene union as denominator."""
    data=read_plot_data()['genes']
    canvas.text(8,y,'Model gene entries',gid='gene_strip_label')
    offset=0
    for key,label,color,txt in [('shared','All 60',BLUE,'white'),
                                ('variable','1–59','#DCE3E8',INK)]:
        count=data[key]; w=width*count/data['union']
        canvas.rect(x+offset,y-1.7,w,3.4,color,gid='gene_strip_'+key)
        canvas.text(x+offset+w/2,y,f'{label}: {count:,} ({100*count/data["union"]:.1f}%)',
                    color=txt,ha='center',gid='gene_strip_'+key+'_label')
        canvas.data_marks.append({'kind':'gene_strip','key':key,'count':count,
                                 'denominator':data['union'],'x_mm':x+offset,
                                 'y_mm':y-1.7,'width_mm':w,'height_mm':3.4})
        offset+=w


def marker_key(canvas, x=49, y=18, spacing=27):
    for i,(key,marker) in enumerate(EXAMPLE_MARKERS.items()):
        xx=x+i*spacing
        canvas.point(xx,y,BLUE,size=3,marker=marker,gid='key_marker_'+key)
        canvas.text(xx+2.3,y,EXAMPLE_NAMES[key],gid='key_label_'+key)


def name_key(canvas, y, x=8, pitch=2.65, col_width=56.3):
    for i,context in enumerate(read_plot_data()['contexts']):
        col,row=divmod(i,20)
        xx=x+col*col_width; yy=y+row*pitch
        canvas.text(xx+3.7,yy,str(context['number']),ha='right',color='#687078',
                    gid='key_number_'+context['output_prefix'])
        canvas.text(xx+5.2,yy,context['display_name'],gid='key_name_'+context['output_prefix'])


def plot_point(canvas,x,y,context,pathway,pointsize=1.5,highlight_size=2.5,
               tag='point',background_marker='o',background_lw=.25):
    prefix=context if isinstance(context,str) else context['output_prefix']
    record=next(v for v in pathway['values'] if v['output_prefix']==prefix)
    highlighted=prefix in EXAMPLE_MARKERS
    marker=EXAMPLE_MARKERS.get(prefix,background_marker)
    size=highlight_size if highlighted else pointsize
    color=BLUE if highlighted else POINT_GREY
    gid=f'{tag}_{pathway["id"]}_{prefix}'
    if marker=='_':
        canvas.ax.plot([x],[y],linestyle='none',marker='_',markersize=size,
                       markeredgecolor=color,markeredgewidth=background_lw,
                       clip_on=False,gid=gid,zorder=3)
    else:
        canvas.point(x,y,color,size=size,marker=marker,gid=gid,zorder=4 if highlighted else 3)
    canvas.data_marks.append({'kind':'context_point','gid':gid,'pathway_id':pathway['id'],
        'output_prefix':prefix,'count':record['count'],'denominator':pathway['parent_count'],
        'pct':record['pct'],'x_mm':x,'y_mm':y,'marker':marker,'marker_size_pt':size,
        'marker_stroke_pt':background_lw if marker=='_' else 0,'highlighted':highlighted})


def swarm_offsets(values,width_mm,marker_size_pt=1.3,max_height_mm=None,
                  glyph_widths_mm=None,glyph_heights_mm=None,gap_mm=.055,step_mm=.025):
    """Deterministic rectangle-clearance packing; only perpendicular displacement.

    Return offsets in input order. Variable glyph dimensions support named
    context symbols and thinner background ticks in compact row distributions.
    """
    n=len(values)
    ws=list(glyph_widths_mm) if glyph_widths_mm is not None else [marker_size_pt*25.4/72]*n
    hs=list(glyph_heights_mm) if glyph_heights_mm is not None else [marker_size_pt*25.4/72]*n
    xs=[v/100*width_mm for v in values]
    offsets=[0.0]*n; placed=[]
    order=sorted(range(n),key=lambda i:(xs[i],i))
    for i in order:
        for step in range(2000):
            candidate=0 if step==0 else ((step+1)//2)*step_mm*(1 if step%2 else -1)
            if all(abs(xs[i]-xs[j])>=(ws[i]+ws[j])/2+gap_mm or
                   abs(candidate-offsets[j])>=(hs[i]+hs[j])/2+gap_mm for j in placed):
                offsets[i]=candidate;placed.append(i);break
        else: raise ValueError('Unable to separate observation glyphs')
    lo=min(o-h/2 for o,h in zip(offsets,hs));hi=max(o+h/2 for o,h in zip(offsets,hs))
    offsets=[o-(lo+hi)/2 for o in offsets]
    if max_height_mm is not None and hi-lo>max_height_mm+1e-8:
        raise ValueError(f'Swarm needs {hi-lo:.3f} mm, available {max_height_mm:.3f} mm')
    return offsets


def retention_matrix(canvas,x,y,width,height,pathways,contexts,transpose=False,tag='matrix'):
    lookup={p['id']:{v['output_prefix']:v for v in p['values']} for p in pathways}
    values=np.array([[lookup[p['id']][c['output_prefix']]['pct'] for p in pathways] for c in contexts])
    if transpose: values=values.T
    nr,nc=values.shape
    canvas.ax.pcolormesh(np.linspace(x,x+width,nc+1),np.linspace(y,y+height,nr+1),values,
        cmap=RETENTION_CMAP,vmin=0,vmax=100,shading='flat',rasterized=False,
        edgecolors='face',linewidth=.25,antialiased=False,gid=tag,zorder=2)
    canvas.axes.append({'kind':'retention_matrix','gid':tag,'x_mm':x,'y_mm':y,
                       'width_mm':width,'height_mm':height,'shape':[nr,nc],'min':0,'max':100})
    for ri in range(nr):
        for ci in range(nc):
            p,c=(pathways[ri],contexts[ci]) if transpose else (pathways[ci],contexts[ri])
            v=lookup[p['id']][c['output_prefix']]
            canvas.data_marks.append({'kind':'retention_cell','matrix_gid':tag,'pathway_id':p['id'],
                'output_prefix':c['output_prefix'],'count':v['count'],'denominator':p['parent_count'],
                'pct':v['pct'],'x_mm':x+ci*width/nc,'y_mm':y+ri*height/nr,
                'width_mm':width/nc,'height_mm':height/nr,'row':ri,'column':ci})


def retention_colorbar(canvas,x,y,width=42,height=1.7,label='Retained reactions (%)'):
    vals=np.tile(np.linspace(0,100,5),(2,1))
    canvas.ax.pcolormesh(np.linspace(x,x+width,5),[y,y+height],vals,cmap=RETENTION_CMAP,
        vmin=0,vmax=100,shading='gouraud',edgecolors='none',antialiased=False,
        rasterized=False,zorder=2,gid='retention_colour_key')
    for value in (0,50,100):
        xx=x+width*value/100
        canvas.line([xx,xx],[y+height,y+height+.6],lw=.4)
        canvas.text(xx,y+height+2.0,str(value),ha='center')
    if label: canvas.text(x-2,y+height/2,label,ha='right')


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

    def save(self, output_subdir='previews'):
        self.fig.canvas.draw()
        renderer=self.fig.canvas.get_renderer()
        boxes=[]
        for t in self.texts:
            b=t.get_window_extent(renderer)
            xy=self.ax.transData.inverted().transform([[b.x0,b.y0],[b.x1,b.y1]])
            boxes.append({'text':t.get_text(),'font_size_pt':t.get_fontsize(),
                          'x0_mm':float(xy[0,0]),'x1_mm':float(xy[1,0]),
                          'y0_mm':float(xy[1,1]),'y1_mm':float(xy[0,1]),'gid':t.get_gid(),
                          'rotation_deg':float(t.get_rotation()),
                          'anchor_x_mm':float(t.get_position()[0]),
                          'anchor_y_mm':float(t.get_position()[1])})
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
            metadata={'Creator':'iCow Figure 6 reproducible review code'} if ext=='pdf' else None
            self.fig.savefig(ROOT/output_subdir/f'{self.stem}.{ext}',dpi=450,facecolor='white',
                             bbox_inches=None,metadata=metadata)
        plt.close(self.fig)
        return qa
