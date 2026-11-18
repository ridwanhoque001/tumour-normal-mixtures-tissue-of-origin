import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
fig,ax=plt.subplots(figsize=(10,4.4),dpi=300)
ax.set_xlim(0,100);ax.set_ylim(0,48);ax.axis('off')
def box(x,y,w,h,t,fc='#ffffff'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.3,rounding_size=1',fc=fc,ec='black',lw=1.2))
    ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=7.5,color='black',linespacing=1.4)
def arr(x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,lw=1.2,color='black'))
box(1,29,15,11,'TCGA primary\ntumours\n(33 types)','#e8e8e8')
box(1,8,15,11,'GTEx normal\ntissues\n(8 pools)','#e8e8e8')
box(24,18,23,13,'In-silico mixture\na x tumour + (1 - a) x normal\na drawn from 0.3 to 1\nre-rank within sample')
box(53,18,20,13,'Soft labels (mixup)\nensemble of 5 MLPs\ntrained on mixtures')
box(80,18,19,13,'Split conformal\nprediction\n90% coverage','#e8e8e8')
arr(16.5,34,23.5,27);arr(16.5,13,23.5,22);arr(47.5,24.5,52.5,24.5);arr(73.5,24.5,79.5,24.5)
box(53,2,46,9,'Metastatic biopsy (liver, lymph node, bone, lung)\nPrediction set; confident error = set of size one and wrong')
arr(89.5,17.5,89.5,11.6);arr(63,17.5,63,11.6)
ax.plot([76.5,76.5],[13,44],color='black',lw=0.8,ls='--')
ax.text(1,44.5,'Training',fontsize=9,fontweight='bold',color='black')
ax.text(78,44.5,'Calibration and use',fontsize=9,fontweight='bold',color='black')
fig.savefig('fig0_schematic.png',bbox_inches='tight',facecolor='white')
