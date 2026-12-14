"""Rebuild Extended Data Figures 1–2 and their exact plotting records."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parents[1]
DATA = OUT/'data/reconstruction'
INPUTS = DATA/'inputs'
F2 = OUT/'data/Figure2'
from publication_style import apply_publication_style
apply_publication_style(font_family=['Arial','Liberation Sans','DejaVu Sans'])
plt.rcParams.update({'font.size':7, 'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,
                     'axes.titleweight':'normal','font.family':['Arial','Liberation Sans','DejaVu Sans'],'axes.linewidth':.55,
                     'xtick.major.size':2.2,'ytick.major.size':2.2, 'axes.grid':False,
                     'axes.edgecolor':'#32363a','text.color':'#242a30','xtick.color':'#32363a',
                     'ytick.color':'#32363a','axes.labelcolor':'#242a30','svg.fonttype':'none',
                     'pdf.fonttype':42,'savefig.bbox':None, 'savefig.transparent':False})
BLUE='#467CA6'; INK='#263238'; GRAY='#69747B'; LGRAY='#BBC2C6'
def rows(f):
    with f.open(newline='') as h: return list(csv.DictReader(h,delimiter='\t'))
def tsv(name, headers, data):
    DATA.mkdir(parents=True,exist_ok=True)
    with (DATA/name).open('w',newline='') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(headers);w.writerows(data)
def save(fig,code,cap):
    for sub in ('figures','captions'): (OUT/sub).mkdir(exist_ok=True)
    for ext in ('svg','pdf','png'): fig.savefig(OUT/'figures'/f'{code}.{ext}',dpi=450,facecolor='white')
    (OUT/'captions'/f'{code}.txt').write_text(cap.strip()+'\n')
    plt.close(fig)
def figure(h): return plt.figure(figsize=(180/25.4,h/25.4),facecolor='white')
def mmfig(fig,x,y,s,**kwargs):
    w,h=fig.get_size_inches()*25.4
    return fig.text(x/w,1-y/h,s,**kwargs)
def axes(fig,x,y,w,h):
    W,H=fig.get_size_inches()*25.4
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def prep(ax):
    ax.spines[['top','right']].set_visible(False);ax.grid(False)
    ax.tick_params(width=.55, pad=2)
def build_ed1():
    matrix=rows(F2/'all_subsystem_compartment_matrix.tsv');fa=next(r for r in matrix if r['subsystem']=='Fatty acid oxidation')
    labels={'mitochondria':'Mitochondria','peroxisome_glyoxysome':'Peroxisome/glyoxysome','cytoplasm':'Cytoplasm','multi_compartment':'Multiple compartments','endoplasmic_reticulum':'Endoplasmic reticulum','extracellular':'Extracellular space','golgi_apparatus':'Golgi apparatus','lysosome':'Lysosome','nucleus':'Nucleus'}
    counts=[int(fa[k+'_reaction_annotations']) for k in labels];assert sum(counts)==817
    tsv('ED1A_compartments.tsv',['Compartment class','Reaction count'],zip(labels.values(),counts))
    source=rows(INPUTS/'SF2_shared_subsystem_concordance.tsv')
    pairs=[(r['subsystem'],int(r['icow_reactions']),int(r['bta_reactions'])) for r in source]
    assert len(pairs)==len(set(r[0] for r in pairs))==75
    for r,(_,a,b) in zip(source,pairs):
        assert abs(float(r['icow_share_total_reactions_percent'])-100*a/10919)<1e-7
        assert abs(float(r['bta_share_total_reactions_percent'])-100*b/13278)<1e-7
    tsv('ED1B_shared_labels.tsv',['Subsystem','iCow reaction count','BtaSBML2986 reaction count','iCow total reactions','BtaSBML2986 total reactions','iCow share','BtaSBML2986 share'],[(n,a,b,10919,13278,a/10919,b/13278) for n,a,b in pairs])
    fig=figure(87)
    mmfig(fig,2,5,'A',fontsize=9,fontweight='bold',va='center')
    mmfig(fig,93,5,'B',fontsize=9,fontweight='bold',va='center')
    mmfig(fig,8,5,'Fatty acid oxidation',fontsize=7.25,fontweight='bold',va='center')
    mmfig(fig,99,5,'Shared subsystem labels',fontsize=7.25,fontweight='bold',va='center')
    left=axes(fig,34.5,13,46,55)
    left.barh(range(9),counts,height=.5,color=BLUE,edgecolor='none')
    left.set_yticks(range(9),labels.values());left.tick_params(axis='y',length=0);left.set_ylim(8.6,-.6)
    left.set_xlim(0,372); left.set_xticks([0,100,200,300]);left.set_xlabel('Reactions',labelpad=5)
    for i,v in enumerate(counts):left.annotate(str(v),(v,i),xytext=(3.4,0),textcoords='offset points',va='center',fontsize=7,color=INK)
    prep(left);left.spines['left'].set_visible(False);left.spines['bottom'].set_bounds(0,300)
    ax=axes(fig,108,13,55,55)
    ax.set_xscale('log');ax.set_yscale('log');ax.set_xlim(.005,12);ax.set_ylim(.005,12)
    ax.plot([.005,12],[.005,12],color=LGRAY,linewidth=.7,linestyle=(0,(3,2)),zorder=0)
    highlights={'Fatty acid oxidation':(-6,1,'right','bottom'),'Drug metabolism':(29,-18,'right','top')}
    for n,a,b in pairs:
        xx,yy=100*b/13278,100*a/10919
        ax.plot(xx,yy,marker='o',ls='',ms=4 if n in highlights else 3.1,mec=BLUE if n in highlights else GRAY,mfc=BLUE if n in highlights else 'none',mew=.7)
        if n in highlights:
            dx,dy,ha,va=highlights[n]
            ax.annotate(n,(xx,yy),xytext=(dx,dy),textcoords='offset points',ha=ha,va=va,fontsize=7,color=INK,
                        bbox=dict(facecolor='white',edgecolor='none',pad=.25),arrowprops=dict(arrowstyle='-',lw=.5,color=GRAY,shrinkA=1.6,shrinkB=2.4))
    for axis in (ax.xaxis,ax.yaxis):
        axis.set_ticks([.01,.1,1,10]);axis.set_ticklabels(['0.01','0.1','1','10']);axis.set_minor_locator(NullLocator())
    ax.set_xlabel('BtaSBML2986 reactions (%)',labelpad=5);ax.set_ylabel('iCow reactions (%)',labelpad=4);prep(ax)
    save(fig,'ED1',"""Subsystem representation in the bovine reconstructions.
A. Compartment assignments for the 817 iCow reactions annotated as fatty acid oxidation. Each reaction contributes once. The multiple-compartment class contains reactions with metabolites in more than one compartment. B. Each point represents one of 75 subsystem labels shared verbatim by iCow and BtaSBML2986. Both axes use logarithmic scales and give the percentage of the model’s full reaction inventory assigned to each label (10,919 reactions in iCow and 13,278 in BtaSBML2986). The dashed line marks equal shares. Filled points identify fatty acid oxidation and drug metabolism. Subsystem assignments overlap, and the reconstructions differ in how they subdivide fatty acid oxidation.""")
def build_ed2():
    neg=rows(INPUTS/'false_negative_support_reactions.tsv')
    changes=rows(INPUTS/'reaction_bound_changes_by_version.tsv')
    culprits={r['rxn_id'] for r in rows(INPUTS/'atp_culprit_reactions.tsv')}
    events=[]
    for rid in ('FCLTc','CPPPGO','PFKh','ACGALK'):
        heme=rid in ('FCLTc','CPPPGO')
        if heme:
            r=next(r for r in neg if r['rxn_id']==rid)
            transition=r['transition']; vals=[r['old_lower_bound'],r['old_upper_bound'],r['lower_bound'],r['upper_bound']]
        else:
            assert rid in culprits
            r=next(r for r in changes if r['rxn_id']==rid and r['transition']=='iCowV12_to_iCowV13')
            transition=r['transition']; vals=[r['lb_before'],r['ub_before'],r['lb_after'],r['ub_after']]
        versions=[v.replace('iCow','') for v in transition.split('_to_')]
        for phase,(v,(lo,hi)) in enumerate(zip(versions,[vals[:2],vals[2:]])):
            events.append(('A' if heme else 'B',rid,r['rxn_name'],v,'After' if phase else 'Before',float(lo) if lo else None,float(hi) if hi else None, 'Absent' if not lo else 'Present'))
    tsv('ED2_reaction_bounds.tsv',['Panel','Reaction ID','Reaction name','Version','State','Lower bound','Upper bound','Model membership'],events)
    fig=figure(72)
    for j,(p,title,outcome) in enumerate([('A','Heme biosynthesis','Cytosolic heme synthesis feasible'),('B','ATP production from inorganic nutrients','Cytosolic ATP production blocked')]):
        x0=1+j*91
        mmfig(fig,x0+1,5,p,fontsize=9,fontweight='bold',va='center')
        mmfig(fig,x0+7,5,title,fontsize=7.2,fontweight='bold',va='center')
        mmfig(fig,x0+7,10.8,outcome,fontsize=7,color='#355d7c',va='center')
        left=x0+31; ax=axes(fig,left,16,49,32)
        series=[r for r in events if r[0]==p];sy=[3.3,2.6,1.0,.3]
        for row,yp in zip(series,sy):
            _,rid,_,version,phase,lo,hi,_=row
            ax.text(-.13,yp,version,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=7,color=INK)
            if phase=='Before':
                ax.text(-.49,yp-.35,rid,transform=ax.get_yaxis_transform(),ha='left',va='center',fontweight='bold',fontsize=7)
            color=BLUE if phase=='After' else GRAY
            if lo is None: ax.annotate('Absent',(0,yp),xytext=(3,0),textcoords='offset points',ha='left',va='center',color=GRAY,fontsize=7)
            elif lo==hi: ax.plot(lo,yp,'o',mfc='white',mec=color,ms=4,clip_on=False)
            else:
                ax.plot([lo,hi],[yp,yp],lw=1.6,color=color,solid_capstyle='butt')
                ax.plot([lo,hi],[yp,yp],ls='',marker='|',ms=5,mew=1.05,color=color)
        ax.set_ylim(-.5,3.95)
        ticks=[-100,0,100]
        ax.set_xlim(-105,105);ax.set_xticks(ticks)
        ax.axvline(0,color='#d2d7d8',lw=.65,zorder=-1)
        ax.set_yticks([]);ax.spines['left'].set_visible(False);ax.spines['bottom'].set_bounds(min(ticks),max(ticks))
        ax.set_xlabel('Flux bounds (mmol gDW$^{-1}$ h$^{-1}$)',labelpad=3);prep(ax)
    handles=[Line2D([],[],color=GRAY,linewidth=1.6,marker='|',markersize=4),
             Line2D([],[],color=BLUE,linewidth=1.6,marker='|',markersize=4),
             Line2D([],[],color=GRAY,linestyle='none',marker='o',markerfacecolor='white',markersize=4)]
    fig.legend(handles,['Before edit','After edit','Fixed at zero'],loc='center',bbox_to_anchor=(.50,1-66/72),
               ncol=3,frameon=False,fontsize=7,handlelength=1.7,columnspacing=2.1,numpoints=1)
    save(fig,'ED2',"""Reaction changes during curation of heme synthesis and ATP production.
A. Cytosolic ferrochelatase (FCLTc) was added in V17, and coproporphyrinogen oxidase (CPPPGO) was reopened in V19. The curated model supported cytosolic heme synthesis with oxygen, ammonium, glucose and ferrous iron supplied. B. The reverse directions of phosphofructokinase (PFKh) and N-acetylgalactosamine kinase (ACGALK) were closed between V12 and V13. These were two of the changes made during ATP curation. The diagnostic required cytosolic ATP production of 3 mmol gDW⁻¹ h⁻¹ with uptake restricted to 12 inorganic exchanges. The blocked outcome describes the collective corrections. Both panels show allowed flux bounds on the same scale before (grey) and after (blue) each edit. The open circle marks a reaction fixed at zero. gDW, grams of dry weight.""")
if __name__=='__main__':
    build_ed1();build_ed2()
