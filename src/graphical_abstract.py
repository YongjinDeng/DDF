"""Plot observed patient counts. This chart uses only tabulated study outcomes."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
root=Path(__file__).resolve().parents[1]/'results'
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','mathtext.default':'regular'})
stats=pd.read_csv(root/'paired_statistics.csv').query("cohort=='PRIMARY37'").set_index('metric')
events=pd.read_csv(root/'events.csv').query("cohort=='PRIMARY37'").set_index('arm')
c=events.loc['C_AVERAGE']
m=events.loc['half_C']
n=int(c.n)
counts=[round(n*stats.loc['both_lower_S1','mean']), int(c.D05down),int(m.V30down),int(m.V30down_up05)]
fig=plt.figure(figsize=(12,4.6))
navy,teal,copper,muted='#102E48','#00746F','#B74926','#425F73'
def t(x,y,s,size=12,color=navy,bold=False):
    fig.text(x,y,s,fontsize=size,color=color,fontweight='bold' if bold else 'normal',va='center')
t(.03,.91,'Gastrointestinal sparing in pancreatic radiotherapy',21,navy,True)
t(.03,.82,f'{n} patients   •   Fixed CT density and surrogate target   •   Reference plan with a 5 mm organ margin',12,muted)
fig.add_artist(plt.Line2D([.03,.97],[.759,.759],lw=1,c='#BACDD6',transform=fig.transFigure))
fig.add_artist(plt.Line2D([.49,.49],[.199,.70],lw=1,c='#BACDD6',transform=fig.transFigure))
for left,heading,labels,values in [(.03,'Two-state plan vs reference',['Design set S1','Third set S2'],counts[:2]),(.52,'50/50 mixture vs reference on S2',['Both V30 values fell','Of these, D0.5cc rose*'],counts[2:])]:
    t(left,.677,heading,15,navy,True)
    t(left,.58,'Lower D0.5cc in both organs' if left<.5 else 'Exploratory fluence mixing',12,muted)
    for j,(lab,k) in enumerate(zip(labels,values)):
        mid=.45-.112*j
        t(left,mid,lab,11.7)
        ax=fig.add_axes([left+.185,mid-.022,.193,.044])
        ax.barh(0,n,color='#E7EFF2')
        if j==1 and left>.5: ax.barh(0,values[0],color='#A1D4CA')
        ax.barh(0,k,color=teal if j==0 else copper)
        ax.set(xlim=(0,n),ylim=(-.4,.4))
        ax.axis('off')
        t(left+.39,mid,f'{k}/{n}' if left<.5 or not j else f'{k}/{values[0]}',12,navy,True)
    t(left,.22,'Organs assessed: stomach/duodenum and small bowel.' if left<.5 else '*D0.5cc rose by >0.5 Gy in at least one organ.',9.6,muted)
fig.add_artist(plt.Rectangle((0,0),1,.143,fc=navy,transform=fig.transFigure))
t(.03,.073,'Lower irradiated volumes did not guarantee lower near-maximum doses.',15,'white',True)
for ext in ['png','pdf']:
    fig.savefig(root/'figures'/('Graphical_Abstract.'+ext),dpi=400)
