"""Render the atlas supplement using the audited TSV output of build_atlas_evidence.py."""
import csv
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

OUT=Path(__file__).resolve().parents[1]

from publication_style import apply_publication_style
apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'],extra_rc={
    'font.size':7,'axes.labelsize':7,'axes.linewidth':.48,'xtick.labelsize':7,
    'ytick.labelsize':7,'xtick.major.width':.48,'ytick.major.width':.48,
    'xtick.major.size':2.1,'ytick.major.size':2.1,'pdf.fonttype':42,'svg.fonttype':'none',
    'savefig.bbox':None,'figure.autolayout':False,'axes.grid':False})
INK='#263238'; BLUE='#467CA6'; TEAL='#438682'; GRAY='#69747B'; RULE='#C7CED1'; LIGHT='#E8ECEE'
# The six atlas display groups use the same colours and order as main Figure 6.
GROUP_COLORS = {
    'Neural and pituitary': '#4D7DA3',
    'Digestive, liver and kidney': '#D29A57',
    'Blood and immune': '#638D72',
    'Reproductive and developmental': '#8E76A4',
    'Muscle and heart': '#A96B72',
    'Other contexts': '#A7AAAC',
}
plt.rcParams.update({'text.color':INK,'axes.edgecolor':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK})
FO=OUT/'figures'; DATA=OUT/'data/atlas'
def data(name):
    with (DATA/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
class Plate:
    def __init__(self,height):
        self.width=180;self.height=height
        self.f=plt.figure(figsize=(180/25.4,height/25.4))
    def text(self,x,y,s,**kwargs):
        return self.f.text(x/180,1-y/self.height,s,ha=kwargs.pop('ha','left'),va=kwargs.pop('va','center'),fontsize=kwargs.pop('size',7),**kwargs)
    def line(self,x1,y1,x2,y2,**kwargs):
        self.f.add_artist(Line2D([x1/180,x2/180],[1-y1/self.height,1-y2/self.height],transform=self.f.transFigure,color=kwargs.pop('color',RULE),linewidth=kwargs.pop('lw',.42),**kwargs))
    def rect(self,x,y,w,h,c):
        self.f.add_artist(Rectangle((x/180,1-(y+h)/self.height),w/180,h/self.height,transform=self.f.transFigure,linewidth=0,facecolor=c))
    def mark(self,x,y,symbol='o',color=BLUE,size=3.1,open_symbol=False):
        self.f.add_artist(Line2D([x/180],[1-y/self.height],transform=self.f.transFigure,linestyle='none',marker=symbol,markersize=size,markeredgewidth=.6,markeredgecolor=color,markerfacecolor='white' if open_symbol else color))
    def panel(self,x,y,s): self.text(x,y,s,size=9,weight='bold')
    def save(self,stem):
        for ext in ('svg','pdf','png'):
            self.f.savefig(FO/(stem+'.'+ext),dpi=450,facecolor='white',bbox_inches=None,pad_inches=0)
        plt.close(self.f)
def scale(p,x,y,width,maximum,ticks,number_format=None):
    p.line(x,y,x+width,y,color=INK)
    for n in ticks:
        loc=x+width*n/maximum;p.line(loc,y,loc,y+.9,color=INK)
        p.text(loc,y+2.0,format(n,number_format or 'd'),ha='center',va='top',size=6.3)
def ed3():
    p=Plate(185);p.panel(2.2,4.5,'A')
    qc=data('library_stages');base=40;width=56
    for i,r in enumerate(qc):
        y=6.4+i*5.7;v=int(r['libraries'])
        p.text(base-1.8,y,r['stage'],size=6.8,ha='right')
        p.rect(base,y-1,width*v/9000,2,BLUE if i==3 else '#84939B')
        p.text(base+width*v/9000+1.4,y,f'{v:,}',size=6.7)
    scale(p,base,27.9,width,9000,[0,3000,6000,9000],',d')
    p.text(base+width/2,36.0,'RNA-seq libraries',ha='center',size=7)
    libs=data('library_counts')
    groups=list(dict.fromkeys(r['display_group'] for r in libs))
    assert groups == list(GROUP_COLORS)
    candidates=data('candidate_contexts')
    pending=[r for r in candidates if r['release_status']=='blocked_pending_task_curation']
    assert len(candidates)==len(libs)+len(pending)
    p.text(118,6.4,'Candidate contexts',weight='bold')
    p.text(173,6.4,str(len(candidates)),ha='right',weight='bold')
    p.line(118,9.7,173,9.7)
    p.text(118,14,'Met acceptance criteria');p.text(173,14,str(len(libs)),ha='right')
    p.text(118,20.5,'Pending task curation');p.text(173,20.5,str(len(pending)),ha='right')
    p.text(118,27.6,'Adipose and intramuscular fat',color=GRAY,size=6.6)
    p.panel(2.2,43.5,'B')
    for col,these in enumerate([groups[:3],groups[3:]]):
        off=col*90
        name_end=off+34.8
        bar_x=off+37
        width=39
        count_x=off+85
        y=44
        for group in these:
            members=[r for r in libs if r['display_group']==group]
            p.rect(off+7,y-.8,1.6,1.6,GROUP_COLORS[group])
            p.text(off+10,y,group,size=7,weight='bold')
            y+=4.5
            bottom=y+(len(members)-1)*3.38
            for tick in (0,400,800):
                guide_x=bar_x+width*tick/800
                p.line(guide_x,y-1.25,guide_x,bottom+1.25,
                       color=RULE if tick==0 else LIGHT,lw=.32,zorder=.3)
            for r in members:
                p.text(name_end,y,r['context'],size=6.8,ha='right')
                count=int(r['rna_seq_libraries_used'])
                p.rect(bar_x,y-.72,width*count/800,1.44,BLUE)
                p.text(count_x,y,str(count),size=6.75,ha='right')
                y+=3.38
            y+=2.8
        scale(p,bar_x,174.5,width,800,[0,400,800])
        p.text(bar_x+width/2,182,'RNA-seq libraries used',ha='center',size=7)
    p.save('ED3')
# Descriptive short names retain the organ or substrate distinction in each original definition.

def ed4():
    p=Plate(205);p.panel(2.2,4.5,'A');p.panel(154,4.5,'B')
    libs=data('library_counts');order={r['output_prefix']:i for i,r in enumerate(libs)}
    assignments=data('task_assignment_matrix')
    columns=data('task_columns')
    positives=[r['task_id']for r in columns if r['panel']=='A']
    negatives=[r['task_id']for r in columns if r['panel']=='B']
    short={r['task_id']:r['figure_label']for r in columns}
    x={t:36.4+2.74*i for i,t in enumerate(positives)}
    x.update({t:155.6+5.35*i for i,t in enumerate(negatives)})
    for t in positives+negatives:
        p.text(x[t],42.2,short[t],size=6.2,rotation=90,ha='left',va='center',rotation_mode='anchor')
    first=45.4;pitch=2.44
    # Key order matches the six directly labelled groups in Extended Data Figure 3.
    p.text(1.7,10,'Context groups',size=6.65,weight='bold')
    key_positions=(14.5,18.9,23.3,28.9,34.5,38.9)
    for (group,color),key_y in zip(GROUP_COLORS.items(),key_positions):
        p.rect(1.7,key_y-.72,1.45,1.45,color)
        label=group.replace('Reproductive and developmental','Reproductive and\ndevelopmental')
        p.text(4.4,key_y,label,size=6.2,linespacing=1.0)
    bottom=first+pitch*(len(libs)-.5)
    for index,task in enumerate(negatives):
        if index%2==0:
            p.rect(x[task]-2.67,first-pitch/2,5.34,bottom-first+pitch/2,'#F2F4F4')
    # Narrow row guides follow the original task assignment order; the faint
    # column guides separate natural blocks of adjacent task IDs.
    for ix in (2,10,13,15,18,19,24,28,31,35,37):
        boundary=(x[positives[ix-1]]+x[positives[ix]])/2
        p.line(boundary,first-pitch*.50,boundary,bottom,color=LIGHT,lw=.28)
    for i,r in enumerate(libs):
        y=first+pitch*i
        group=r['display_group']
        p.text(32.8,y,r['context'],size=6.55,ha='right')
        if i==0 or libs[i-1]['display_group']!=group:
            group_size=sum(v['display_group']==group for v in libs)
            p.rect(33.7,y-pitch*.49,1.12,pitch*group_size-.12,GROUP_COLORS[group])
            p.line(1.7,y-pitch*.5,175,y-pitch*.5,color=RULE,lw=.52)
        elif i%2==0:
            p.line(35.0,y-pitch*.5,175,y-pitch*.5,color=LIGHT,lw=.24)
    p.line(151,43.5,151,bottom,color=RULE,lw=.48)
    gmarkers={'Feasible':('o',BLUE,2.85,False),'Below threshold':('o',TEAL,3.45,False),'Target absent':('s',INK,3.4,True),'Required input absent':('^','#915344',4.1,False)}
    for r in assignments:
        t=r['task_id']
        if t in x and r['assigned']=='True':
            y=first+order[r['output_prefix']]*pitch
            p.mark(x[t],y,*gmarkers[r['outcome']])
    ly=194
    for sx,sy,key,label in [(5,ly,'Feasible','Assigned and feasible'),(50,ly,'Below threshold','Target below threshold'),(102,ly,'Target absent','Target absent'),(138,ly,'Required input absent','Required input absent')]:
        p.mark(sx,sy,*gmarkers[key]);p.text(sx+2.4,sy,label,size=6.65)
    p.text(5,200,'Blank cells indicate unassigned context–task pairs.',size=6.55,color=GRAY)
    p.save('ED4')
if __name__=='__main__':
    ed3()
    ed4()
