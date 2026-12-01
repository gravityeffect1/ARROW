"""Generate descriptive benchmark figures; no independence assumptions."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import numpy as np
out=Path('results/archiveii'); figs=Path('figures/archiveii'); figs.mkdir(parents=True,exist_ok=True)
df=pd.read_csv(out/'predictions.csv'); methods=['MFE','Centroid','MEA']; colors=['#7864d6','#17a6a0','#ed8769']
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name):
    fig.tight_layout(); fig.savefig(figs/(name+'.png'),dpi=280); fig.savefig(figs/(name+'.svg')); plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5)); data=[df.loc[df.method==m,'f1'].dropna() for m in methods]; v=ax.violinplot(data,showmedians=True); 
for body,c in zip(v['bodies'],colors): body.set_facecolor(c); body.set_alpha(.8)
ax.set(xticks=[1,2,3],xticklabels=methods,ylabel='Structural F1',title='RNA secondary-structure reconstruction'); save(fig,'estimator_distributions')
fig,ax=plt.subplots(figsize=(9,5)); tab=df.groupby(['family','method']).f1.mean().unstack().reindex(columns=methods); tab.plot.bar(ax=ax,color=colors); ax.set(ylabel='Mean structural F1',xlabel='',title='Performance across RNA families'); ax.legend(frameon=False); save(fig,'family_performance')
fig,ax=plt.subplots(figsize=(8,5)); d=df[df.method=='MFE'].dropna(subset=['f1','diversity_per_nt']); stats=[]
for fam,g in d.groupby('family'):
    ax.scatter(g.diversity_per_nt,1-g.f1,label=fam,s=12,alpha=.55); rho=spearmanr(g.diversity_per_nt,1-g.f1).statistic if len(g)>2 else np.nan; stats.append({'family':fam,'n':len(g),'spearman_rho_error':rho})
ax.set(xlabel='Ensemble diversity / nucleotide',ylabel='1 − structural F1',title='Thermodynamic uncertainty and reconstruction error'); ax.legend(frameon=False); save(fig,'uncertainty_error'); pd.DataFrame(stats).to_csv(out/'uncertainty_by_family.csv',index=False)
wide=df.pivot(index=['id','family'],columns='method',values='f1').dropna(); delta=wide[['Centroid','MEA']].subtract(wide.MFE,axis=0); delta.to_csv(out/'paired_differences.csv'); fig,ax=plt.subplots(figsize=(8,5)); ax.hist(delta.Centroid,bins=30,alpha=.65,color=colors[1],label='Centroid − MFE'); ax.hist(delta.MEA,bins=30,alpha=.65,color=colors[2],label='MEA − MFE'); ax.axvline(0,color='black',ls='--'); ax.set(xlabel='Paired F1 difference',ylabel='RNA count',title='Estimator improvements on identical sequences'); ax.legend(frameon=False); save(fig,'paired_differences')
