import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path
base=Path(__file__).resolve().parents[1];p=base/'results';dest=p/'figures';dest.mkdir(exist_ok=True)
ink='#142e43';teal='#00796f';red='#c05130';gray='#637383';blue='#346489';grid='#dbe4ea';light='#eff4f6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':grid,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.major.size':0,'ytick.major.size':0,'svg.fonttype':'none','pdf.fonttype':42})
def save(f,name):
 f.savefig(dest/(name+'.pdf'));f.savefig(dest/(name+'.png'),dpi=600);f.savefig(dest/(name+'.svg'));plt.close(f)
def stat(a):
 a=np.asarray(a);ids=np.random.default_rng(20261213).integers(len(a),size=(20000,len(a)))
 return a.mean(),*np.quantile(a[ids].mean(axis=1),[.025,.975])
def interval(ax,i,arr,color,marker='o'):
 m,l,h=arr
 ax.plot([l,h],[i,i],lw=2,color=color,solid_capstyle='round');ax.plot(m,i,marker,color=color,ms=6)
def header(f,x,y,s):f.text(x,y,s,weight='bold',size=12.2)
def style(ax):
 ax.grid(axis='x',color=grid,lw=.65);ax.set_axisbelow(True);ax.axvline(0,color=gray,lw=.9,ls='--')
f=plt.figure(figsize=(10,6.9));ax=f.add_axes([0,0,1,1]);ax.axis('off')
def txt(x,y,s,size=10,c=ink,b=False,align='left'):
 ax.text(x,y,s,ha=align,va='center',fontsize=size,color=c,weight='bold' if b else 'normal')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y),w,h,color=c,lw=0))
flow=pd.read_csv(base/'data/PATIENT_FLOW.csv')
bank=pd.read_csv(base/'data/CANDIDATE_BANK.csv')
assert [flow[x].sum() for x in ('FULL38','PRIMARY37','SENS35')]==[38,37,35]
assert bank.Patient.isin(flow[flow.PRIMARY37].Patient).sum()==1892
txt(.038,.95,'A    Patient selection and plan design',13,b=True)
for x,num,cap in [(.04,40,'Public cohort'),(.285,38,'After 2 pilots'),(.53,37,'Primary analysis'),(.775,35,'Sensitivity analysis')]:
 txt(x,.855,str(num),21,teal,True);txt(x,.80,cap,10,ink,True)
 if num!=35:txt(x+.175,.852,'→',20,gray)
txt(.04,.736,'One incomplete solver budget (37 of 38 retained)   •   Two development cases excluded in sensitivity analysis',9.5,gray)
rect(.04,.633,.92,.065,ink);txt(.50,.665,'37 patient-specific libraries   /   1,892 eligible candidates   /   4 plans selected per patient',11,'white',True,'center')
txt(.038,.569,'B    Four plans evaluated on three contour states',13,b=True)
for x,s in [(.044,'Plan'),(.183,'Selection criterion'),(.586,'S0   Planning CT'),(.735,'S1   CBCT 1'),(.889,'S2   CBCT 2')]:txt(x,.504,s,9.3,gray,True,'center' if x>.5 else 'left')
for j,(k,t,states) in enumerate([('P0','Planning contours',[1,0,0]),('P1','First CBCT contours',[0,1,0]),('PRV','Planning contours + 5 mm',[1,0,0]),('C','Equal S0 and S1 penalties',[1,1,0])]):
 y=.447-.064*j
 txt(.044,y,k,11,ink,True);txt(.182,y,t)
 for x,state in zip([.586,.735,.889],states):
  rect(x-.071,y-.027,.142,.055,teal if state else ('#e0e9f1' if x>.85 else light))
  txt(x,y,'Design + score' if state else 'Score only',9,'white' if state else ink,False,'center')
txt(.043,.191,'Fixed inputs',10.5,ink,True);txt(.183,.191,'CT density, target proxy, lung masks, beams and dose influence matrix',10.5)
txt(.043,.142,'Check',10.5,ink,True);txt(.183,.142,'No within-plan change in target or lung metrics across contour states',10.5)
rect(.04,.032,.92,.07,light);txt(.5,.068,'Prior S2 disclosure   →   Four-plan selection locked   →   Exploratory S2 evaluation   →   Post hoc mixing',10,blue,True,'center')
save(f,'DDF07_Fig1')
ids=pd.read_csv(base/'data/PATIENT_FLOW.csv').query('PRIMARY37').Patient.tolist()
cross=pd.read_csv(p/'CROSSOVER.csv').query("Patient in @ids")
f=plt.figure(figsize=(10,7.4))
for j,o in enumerate(['Stomach','Bowel']):
 x=.097+.474*j;header(f,x-.05,.937,['A    Stomach / duodenum','B    Small bowel'][j])
 ax=f.add_axes([x,.508,.36,.377])
 q=cross[(cross.Organ==o)&(cross.Endpoint=='D0p5cc')];ok=(q.Delta0>0)&(q.Delta1>0)
 ax.axvspan(0,8.2,ymin=2.6/16.1,color='#edf6f4');ax.axvline(0,color=gray,lw=.8);ax.axhline(0,color=gray,lw=.8)
 ax.set_xlim(-1.2,8.2);ax.set_ylim(-2.6,13.5);ax.set_xticks([0,2,4,6,8]);ax.scatter(q.Delta0,q.Delta1,c=np.where(ok,teal,red),s=36,alpha=.82,edgecolors='white',linewidth=.6)
 ax.text(.97,.915,str(ok.sum())+'/37 positive in both',transform=ax.transAxes,ha='right',color=teal,weight='bold')
 ax.set_xlabel('P1 − P0 on S0 (Gy)',labelpad=5);ax.set_ylabel('P0 − P1 on S1 (Gy)',labelpad=5)
header(f,.047,.39,'C    Mean crossover contrast, J')
for j,(x,k,name) in enumerate([(.247,'D0p5cc','D0.5cc (Gy)'),(.696,'V30','V30 (cc)')]):
 ax=f.add_axes([x,.188,.213,.135]);style(ax);ax.set_xlim(0,3.8);ax.set_ylim(-.5,1.5);ax.set_xticks([0,1,2,3]);ax.set_xlabel(name)
 for i,o in enumerate(['Stomach','Bowel']):
  q=cross[(cross.Endpoint==k)&(cross.Organ==o)];interval(ax,1-i,stat(q.J),blue)
  ax.text(3.95,1-i,str(((q.Delta0>0)&(q.Delta1>0)).sum())+'/37',va='center',fontsize=10,weight='bold')
 ax.text(3.85,1.69,'Both > 0',color=gray,fontsize=9)
 ax.set_yticks([1,0],['Stomach / duodenum','Small bowel'] if j==0 else ['',''])
f.text(.05,.046,'J averages the two within-state differences. Bars show 95% patient bootstrap intervals. Counts use unrounded values.',size=9,color=gray)
save(f,'DDF07_Fig2')
d=pd.read_csv(p/'paired_76.csv').query("patient in @ids").sort_values('patient')
f=plt.figure(figsize=(10.3,9.6))
orgs=['Stomach','Bowel'];names=['Stomach / duodenum','Small bowel']
for j,o in enumerate(orgs):
 r=d[d.organ==o];x=.17+.465*j
 header(f,x-.03,.958,'AB'[j]+'    '+names[j])
 ax=f.add_axes([x,.697,.316,.225])
 ax.axhline(0,color=gray,ls='--',lw=.9);ax.set_xlim(-.24,1.24);ax.set_ylim(-7.4,5.7)
 for _,a in r.iterrows():
  ax.plot([0,1],[a.diff_S1,a.diff_S2],color=blue if a.change>0 else '#a3a7ac',alpha=.42,lw=1,marker='o',ms=3)
 ax.plot([0,1],[r.diff_S1.mean(),r.diff_S2.mean()],color=ink,lw=2.8,marker='D',ms=6)
 ax.set_xticks([0,1],['S1','S2']);ax.set_yticks(np.arange(-6,5,2));ax.grid(axis='y',lw=.6,color=grid);ax.set_axisbelow(True)
 if j==0:ax.set_ylabel('C − PRV, D0.5cc (Gy)')
 ax.text(.04,.92,str((r.change>0).sum())+'/37 increased',transform=ax.transAxes,fontweight='bold',color=blue)
 header(f,x-.03,.637,'CD'[j]+'    Mean paired differences')
 a=f.add_axes([x,.407,.316,.195]);style(a)
 series=[r.diff_S0,r.diff_S1,r.diff_S2,r.change,r.vs_design_mean]
 a.set_ylim(-.6,4.6);a.set_xlim(-2.35,2.65);a.set_xticks([-2,-1,0,1,2]);a.set_xlabel('Difference (Gy)',labelpad=5)
 for i,v in enumerate(series):interval(a,4-i,stat(v),[blue,blue,teal,red,red][i])
 a.set_yticks(range(4,-1,-1),['S0','S1','S2','S2 − S1','S2 − mean(S0,S1),\npost hoc'],fontsize=8.4)
 a.axhline(1.5,color=grid,lw=1)
z=pd.read_csv(p/'third_state.csv').query('cohort=="PRIMARY37"')
z.to_csv(dest/'Fig3E_source.csv',index=False)
header(f,.049,.302,'E    D0.5cc on S2 relative to P0')
for j,o in enumerate(orgs):
 x=.17+.465*j
 a=f.add_axes([x,.105,.316,.132]);style(a)
 a.set_title(names[j],fontsize=10.5,loc='center',pad=6)
 a.set_xlim(-2.61,.55);a.set_xticks([-2.5,-2,-1.5,-1,-.5,0,.5]);a.set_ylim(-.55,2.55)
 a.set_yticks([2,1,0],['P1','PRV','C']);a.set_xlabel('Plan − P0 (Gy)',labelpad=4)
 for i,arm in enumerate(['P1','B_PRV0','C_AVERAGE']):
  w=z[(z.organ==o)&(z.arm==arm)].iloc[0]
  interval(a,2-i,(w.difference,w.lo,w.hi),[gray,teal,blue][i])
  a.text(.58,2-i,f'{w.difference:+.2f}'.replace('-','−'),va='center',fontsize=9.2,color=ink)
f.text(.047,.022,'Diamonds show cohort means in A and B. Bars indicate 95% patient bootstrap intervals. In C, the S0 interval is narrower than the marker.',size=9,color=gray)
save(f,'DDF07_Fig3')
def up(y):return .385+.615*y
m=pd.read_csv(p/'paired_S2.csv').query("patient in @ids")
arms=['C_AVERAGE','half_C','HybridLine'];labels=['Two-state C','Fixed 50:50','HybridLine']
f=plt.figure(figsize=(10.7,9.9))
for j,(k,tit,lim) in enumerate([('D05','D0.5cc (Gy)',(-.91,1.1)),('V30','V30 (cc)',(-1.79,.95))]):
 x=.139+j*.475
 header(f,x-.09,up(.93),'AB'[j]+'    '+tit+' relative to PRV at S2')
 ax=f.add_axes([x,up(.57),.325,.181]);style(ax)
 ax.set_yticks([2,1,0],labels);ax.set_ylim(-.48,2.48);ax.set_xlim(*lim)
 for i,ar in enumerate(arms):
  for ii,o in enumerate(orgs):
   interval(ax,2-i+.13-.26*ii,stat(m[m.arm==ar][k+'_'+o]),[teal,blue][ii],['o','s'][ii])
 ax.set_xlabel('Mean paired difference (95% CI)',fontsize=9)
for x,c,s,lab in [(.32,teal,'●',names[0]),(.563,blue,'■',names[1])]:
 f.text(x,up(.448),s,color=c,fontsize=13);f.text(x+.022,up(.45),lab,size=10)
header(f,.049,up(.365),'C    Patient-level outcomes at S2')
ax=f.add_axes([.142,up(.174),.806,.096]);ax.set_xlim(0,37);ax.set_ylim(0,3);ax.axis('off')
ix=m[m.arm=='C_AVERAGE'].sort_values(['D05_Stomach','patient']).patient
ordered=m.copy()
ordered['plot_column']=ordered.patient.map({pid:i+1 for i,pid in enumerate(ix)})
ordered.sort_values(['plot_column','arm']).to_csv(dest/'Fig4C_source.csv',index=False)
for i,ar in enumerate(arms):
 a=m[m.arm==ar].set_index('patient').loc[ix];ax.text(-.5,2.5-i,labels[i],ha='right',va='center',fontsize=10)
 for l,(_,r) in enumerate(a.iterrows()):
  color=(teal if r.both else '#b6ded9') if r.V30down else light
  ax.add_patch(Rectangle((l+.04,2-i+.05),.92,.9,facecolor=color))
  if r.up05:ax.plot(l+.5,2.5-i,'^',color='#b73513',ms=6.6)
for x,col,lb in [(.055,teal,'All four endpoints lower'),(.321,'#b6ded9','Both V30 lower¹'),(.554,light,'Other'),(.669,'#b73513','Either D0.5cc up >0.5 Gy')]:
 f.text(x,up(.105),'▲' if x>.6 else '■',color=col,fontsize=14);f.text(x+.023,up(.107),lb,size=9.2)
f.text(.055,up(.038),'Each column denotes one patient, aligned across rows.   ¹ Both V30 values decreased, but at least one D0.5cc did not.',color=gray,size=9)
header(f,.049,.355,'D    Fixed PRV fluence fraction g and a patient-specific mixture')
raw=pd.read_csv(base/'data/all_comparisons_input.csv').query("patient in @ids")
grid4=[]
for j,o in enumerate(orgs):
 x=.117+.468*j;ax=f.add_axes([x,.093,.351,.2])
 a=raw[raw.organ==o].pivot(index='patient',columns=['arm','state'],values='D05')
 ax.axhline(0,color=gray,ls='--',lw=.8);ax.set_xlim(-.15,1.58);ax.set_ylim(-2.48,1.32)
 ax.axvspan(1.16,1.58,color=light);ax.set_title(names[j],size=10,weight='bold',color=ink)
 for i,(st,col) in enumerate(zip(['S0','S1','S2'],[gray,blue,red])):
  order=['C_AVERAGE','half_C','B_PRV0','HybridLine']
  yy=[stat(a[ar][st]-a.B_PRV0[st]) for ar in order]
  for ar,g,(v,l,h) in zip(order,['0','0.5','1','patient-specific'],yy):
   grid4.append([o,st,ar,g,len(a),v,l,h])
  ax.plot([0,.5,1],[yy[k][0] for k in (0,1,2)],lw=1.4,color=col,alpha=.82,zorder=2)
  for n,(v,l,h) in enumerate(yy):
   if n==2:continue
   xpos=[0,.5,1,1.37][n]+((i-1)*.051 if n==3 else 0)
   ax.vlines(xpos,l,h,color=col,lw=1.3);ax.hlines([l,h],xpos-.018,xpos+.018,color=col,lw=1.15)
   ax.scatter(xpos,v,s=36,marker=['s','o','D'][i],color=col,label=st if n==0 else None,zorder=3)
 ax.scatter(1,0,color=ink,s=27,zorder=4);ax.set_xticks([0,.5,1,1.37],['0 (C)','0.5','1 (PRV)','HybridLine'],fontsize=8.8)
 if j==0:ax.set_ylabel('Plan − PRV, D0.5cc (Gy)',size=9);ax.legend(ncol=3,loc='lower right',frameon=False,fontsize=8,columnspacing=.4,handletextpad=0)
f.text(.054,.024,'Lines join the three evaluated weights only. The separate HybridLine points use patient-specific weights and are offset for clarity.',size=9,color=gray)
save(f,'DDF07_Fig4')

pd.DataFrame(grid4,columns=['organ','state','arm','PRV_fraction','n','mean_Gy','lo_Gy','hi_Gy']).to_csv(dest/'Fig4D_source.csv',index=False)
