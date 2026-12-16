from pathlib import Path
import base64
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.calibration import calibration_curve
from sklearn.metrics import roc_curve
r=Path('results')
m=pd.read_csv(r/'qc/samples.csv',index_col=0)
d=pd.read_csv(r/'differential_methylation/sites.csv.gz')
d['gene']=d.probe.map({'cg00249511':'SCT'})
d.head(50).to_csv(r/'differential_methylation/leaders.csv',index=False)
p=pd.read_csv(r/'classification/predictions.csv')
s=pd.read_csv(r/'simulation/detection.csv')
perf=pd.read_csv(r/'classification/metrics.csv').head(3)
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.titlelocation':'left','axes.titleweight':'bold','font.size':10,'axes.prop_cycle':plt.cycler(color=['#097870','#d35830','#415698','#8a497e','#787424'])})
def pair():
    return plt.subplots(1,2,figsize=(11,4),layout='constrained')[1]
def save(name):
    path=r/'figures'/name
    for ext in ['pdf','png']:
        plt.savefig(path.with_suffix('.'+ext),dpi=300)
    plt.close()
    return '<img alt="'+name+'" src="data:image/png;base64,'+base64.b64encode(path.with_suffix('.png').read_bytes()).decode()+'">'
def table(df):
    return df.round(4).fillna('').to_html(index=False,border=0)
html="""<!doctype html><meta charset=utf-8><title>Lung tissue methylation</title>
<style>body{max-width:1050px;margin:5% auto;font:17px/1.55 system-ui;color:#19344a;padding:16px}h2{color:#097870;border-top:2px solid;padding-top:18px}img{width:100%}table{font-size:14px;width:100%;text-align:right}td,th{padding:5px}tr:nth-child(odd){background:#edf6f4}</style>
<b>GSE66836 &nbsp; / &nbsp; HUMAN LUNG &nbsp; / &nbsp; 450K</b>
<h1>Tissue separation does not guarantee low-fraction detection</h1>
<p>Logistic regression identified 156 of 164 tumors and correctly classified 18 of 19 normal tissues. In a separate simulated count experiment, a beta-binomial detector called 62 of 240 zero-fraction mixtures positive at 1,000 molecules per locus.</p>
<h2>01 &nbsp; Tissue profiles and technical variation</h2>
All 183 arrays passed. Of 456,946 measured rows, 379,893 complete cg probes had SD above 0.02. Chip identity accounted for 71.7% of PC2 variation. Numbers at right index the sorted chip IDs in chips.csv."""
a,b=pair()
for g,t in m.groupby('tissue'):
    a.scatter(t.PC1,t.PC2,s=23,label=g,alpha=.8)
a.legend()
im=b.scatter(m.PC1,m.PC2,c=pd.factorize(m.Sentrix_ID,sort=True)[0]+1,cmap='turbo',s=22)
plt.colorbar(im,ax=b,ticks=[1,4,8,12,16])
for ax,title in zip([a,b],['Tissue','Array chip']):
    ax.set(title=title,xlabel='PC1 (13.3%)',ylabel='PC2 (10.2%)')
html+=save('PCA')
a,b=pair()
for key,color in [('other','#b7c4ce'),('hyper','#c94926'),('hypo','#087773')]:
    z=d[d.direction==key]
    a.scatter(z.delta,-np.log10(z['P.Value']),c=color,s=2,label=key,rasterized=True)
a.legend(markerscale=4)
a.set(title='Adjusted tissue contrast',xlabel='Mean tumor − normal β',ylabel='−log₁₀ P')
b.hist(d.delta,bins=120)
b.set(title='All tested sites',xlabel='Mean tumor − normal β',ylabel='Sites')
html+='<h2>02 &nbsp; Differential methylation</h2>Limma adjusted for chip and recorded gender. At BH q &lt; 0.05 and absolute unadjusted Δβ ≥ 0.10, 29,639 sites gained and 28,796 lost methylation. Unresolved pairs limit inference. Heatmap sites were selected on this full cohort for description only.'+save('effects')
fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
z=pd.read_pickle('data/processed/beta.pkl').loc[d.probe[:16],m.sort_values('tissue').index]
plt.colorbar(ax.imshow(z,aspect='auto',interpolation='nearest',vmin=0,vmax=1,cmap='viridis'),label='β')
ax.set_yticks(range(len(z)),z.index)
ax.set_xticks([9,100],['Normal (19)','Tumor (164)'])
ax.axvline(18.5,color='white')
ax.set_title('Leading sites by moderated P value')
html+=save('heatmap')+table(d[['probe','gene','delta','logFC','direction']].head())
a,b=pair()
for name in ['logistic','forest','prior']:
    a.plot(*roc_curve(p.y,p[name])[:2],label=name)
    y,x=calibration_curve(p.y,p[name],n_bins=5)
    b.plot(x,y,'o-',label=name)
for ax in [a,b]:
    ax.plot([0,1],[0,1],'--',color='gray')
    ax.legend()
a.set(title='Held-out discrimination',xlabel='False positive rate',ylabel='True positive rate')
b.set(title='Calibration • occupied bins',xlabel='Mean prediction',ylabel='Observed tumor share')
html+='<h2>03 &nbsp; Cross-sex validation</h2>Two reciprocal folds, fixed threshold 0.5. Pair separation assumes consistent gender labels. Only 19 controls inform specificity (exact 95% interval 74.0–99.9% for both fitted models).'+table(perf.iloc[:,:10])+save('validation')
a,b=pair()
sub=s.query("scenario=='dispersed' and target==.95")
for depth,g in sub.query("method=='BB'").groupby('depth'):
    a.plot(g.groupby('fraction').positive.mean().values,'o-',label=str(depth))
for method,g in sub.query('depth==1000').groupby('method'):
    b.plot(g.groupby('fraction').coverage.mean().values,'o-',label=method)
for ax in [a,b]:
    ax.set_xticks(range(9),['0','.1','.25','.5','1','2','5','10','20'])
    ax.set(xlabel='Tissue mixture fraction (%)',ylim=(-.02,1.04))
    ax.legend(ncol=2,fontsize=8)
a.set(title='Beta-binomial calls by depth',ylabel='Positive fraction')
b.set(title='Interval coverage at depth 1,000',ylabel='Fraction covering truth')
b.axhline(.95,ls='--',color='gray')
html+='<h2>04 &nbsp; Synthetic tissue mixtures</h2>Each point averages two sets of 120 draws from held-out profiles. The zero point measures false positives. Thresholds targeted 95% specificity on development simulations. Overdispersion ρ = 0.01. Repeated draws reuse donors.'+save('mixtures')
summary=s.groupby(['scenario','depth','method','target','fraction'],as_index=False).mean(numeric_only=True)
summary['RMSE']=np.sqrt(s.assign(square=s.RMSE**2).groupby(['scenario','depth','method','target','fraction']).square.mean().values)
summary['specificity']=np.where(summary.fraction==0,1-summary.positive,np.nan)
summary.to_csv(r/'simulation/pooled.csv',index=False)
html+='<h3>One percent tissue mixture at depth 1,000</h3>Errors use fraction units. Positive includes all calls above threshold. Inconclusive counts below-threshold calls with overlapping intervals.'+table(summary.query("target==.95 and depth==1000 and fraction==.01 and scenario=='dispersed'")[['method','positive','inconclusive','MAE','RMSE','bias','coverage']])
html+='<p>Reference heterogeneity and poor conditional interval coverage limit inference. These tissue mixtures do not represent plasma cfDNA. No detection limit or clinical performance is established. See README for provenance, annotation sources and methods.</p>'
Path('reports/analysis.html').write_text(html)
