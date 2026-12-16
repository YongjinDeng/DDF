"""Coverage after expanding the proxy, from precomputed candidate-level records."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
base=Path(__file__).resolve().parents[1]
s=pd.read_csv(base/'results/target_patients.csv').query('mm==3').sort_values('max_V35625_pct',ascending=False)
x=np.arange(1,len(s)+1);y=s.max_V35625_pct.to_numpy()
assert (y>=95).sum()==2 and s.eligible.tolist()[:2]==[11,1]
ink='#142e43';teal='#00796f';red='#b54829';gray='#617681';grid='#d6e1e5'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':grid,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':0,'ytick.major.size':0,'svg.fonttype':'none','pdf.fonttype':42})
f,ax=plt.subplots(figsize=(8.95,4.48));f.subplots_adjust(left=.098,bottom=.17,right=.975,top=.90)
ax.set_xlim(.1,37.9);ax.set_ylim(81,99.5);ax.set_yticks([82,85,90,95,98]);ax.set_xticks([1,5,10,15,20,25,30,35,37]);ax.set_axisbelow(True);ax.grid(axis='y',lw=.6,color=grid)
ax.axhline(95,color=red,lw=1.3,ls='--')
ax.vlines(x[2:],y[2:],95,color='#b9cdd7',lw=1.6)
ax.scatter(x[2:],y[2:],s=28,color='#326588',zorder=4)
ax.scatter(x[:2],y[:2],s=45,marker='D',color=teal,zorder=4)
ax.text(37.6,95.45,'Required coverage  95%',ha='right',color=red,fontsize=10)
ax.annotate('11 eligible',xy=(1,y[0]),xytext=(2.8,98.12),color=teal,fontsize=10,arrowprops=dict(arrowstyle='-',color=teal,lw=.9))
ax.annotate('1 eligible',xy=(2,y[1]),xytext=(4.8,96.26),color=teal,fontsize=10,arrowprops=dict(arrowstyle='-',color=teal,lw=.9))
ax.text(1.25,84.55,'35 of 37 patients',fontsize=13,weight='bold')
ax.text(1.25,83.05,'All candidates fell below 95% coverage.',fontsize=10.5,color=gray)
ax.set_ylabel('Maximum V35.625 (%)',labelpad=9)
ax.set_xlabel('Patient rank by maximum coverage after 3-mm expansion',labelpad=8)
for fmt in ['png','svg','pdf']:f.savefig(base/'results/figures'/('DDF07_FigS1.'+fmt),dpi=600)
