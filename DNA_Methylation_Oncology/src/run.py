import hashlib
import argparse,json,logging,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency,binomtest
from sklearn.decomposition import PCA
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.dummy import DummyClassifier
from sklearn import metrics
from acquire import align,validate
from fraction import experiment

def panel(x,y,count):
    keep=(np.isnan(x).mean(0)<=.05)&(np.nanstd(x,0)>.02)
    z=x[:,keep]
    med=np.nanmedian(z,0)
    z=np.where(np.isnan(z),med,z)
    a,b=z[y==0],z[y==1]
    score=abs(a.mean(0)-b.mean(0))/(.03+a.std(0)+.25*b.std(0))
    rank=np.argsort(-score)[:count]
    return np.where(keep)[0][rank],med[rank]

def measure(y,p):
    call=p>=.5
    tn,fp,fn,tp=metrics.confusion_matrix(y,call).ravel()
    pr,re,_=metrics.precision_recall_curve(y,p)
    sens=binomtest(tp,tp+fn).proportion_ci()
    spec=binomtest(tn,tn+fp).proportion_ci()
    return dict(AUROC=metrics.roc_auc_score(y,p),PRAUC=metrics.auc(re,pr),
                sensitivity=tp/(tp+fn),specificity=tn/(tn+fp),
                precision=metrics.precision_score(y,call,zero_division=0),
                recall=tp/(tp+fn),F1=metrics.f1_score(y,call),
                Brier=metrics.brier_score_loss(y,p),TN=tn,FP=fp,FN=fn,TP=tp,
                sens_low=sens.low,sens_high=sens.high,spec_low=spec.low,spec_high=spec.high)

def folds(m):
    for tr,te in StratifiedGroupKFold(2).split(m,m.tissue,m.gender):
        assert set(m.gender.iloc[tr]).isdisjoint(m.gender.iloc[te])
        yield tr,te

def run(pilot,cfg,out):
    b=pd.read_pickle('data/processed/beta.pkl')
    m=pd.read_csv('data/processed/samples.csv',index_col=0)
    align(m.index,b.columns)
    if pilot: b=b.iloc[:6000]
    validate(b.values)
    q=out/'qc'
    m['missing']=b.isna().mean()
    m['mean_beta']=b.mean()
    m['sd_beta']=b.std()
    m['duplicate']=pd.Series([hashlib.sha256(v.copy().tobytes()).hexdigest() for v in b.values.T],index=m.index).duplicated()
    assert not m.duplicate.any() and m.missing.max()<.05 and m.sd_beta.min()>.05
    stats=pd.DataFrame(dict(missing=b.isna().mean(1),sd=b.std(axis=1,ddof=0)))
    stats['keep']=(stats.missing==0)&(stats.sd>.02)&b.index.str.startswith('cg')
    stats.to_csv(q/'probes.csv.gz')
    z=b.loc[stats.keep]
    logging.info('raw %s retained %s',b.shape,z.shape)
    z.index.to_series().to_csv(q/'retained.txt',index=False,header=False)
    z.values.T.copy().tofile(q/'values.bin')
    pca=PCA(2,svd_solver='randomized',random_state=cfg['seed'])
    m[['PC1','PC2']]=pca.fit_transform(z.values.T)
    m.to_csv(q/'samples.csv')
    tab=pd.crosstab(m.Sentrix_ID,m.tissue)
    tab.to_csv(q/'chips.csv')
    logging.info('PCA %s chip chi2 p (sparse) %g',pca.explained_variance_ratio_,chi2_contingency(tab).pvalue)
    for pc in ['PC1','PC2']:
        logging.info('%s chip variance share %.3f',pc,1-m.groupby('Sentrix_ID')[pc].transform(lambda x:x-x.mean()).var()/m[pc].var())
    del z
    subprocess.run(['Rscript','scripts/dm.R',str(out)],check=True)
    c=out/'classification'
    x=b.loc[b.index.str.startswith('cg')].T
    y=(m.tissue=='Tumor').astype(int).values
    pred=pd.DataFrame(dict(y=y,fold=m.gender),index=m.index)
    rows=[]
    for tr,te in folds(m):
        group=m.gender.iloc[te[0]]
        logging.info('holdout %s',group)
        ix,med=panel(x.values[tr],y[tr],cfg['markers'])
        features=x.iloc[:,ix].fillna(dict(zip(x.columns[ix],med))).values.astype(float)
        train,test=features[tr],features[te]
        models={'prior':DummyClassifier(strategy='prior'),
                'logistic':make_pipeline(StandardScaler(),LogisticRegression(C=.1,class_weight='balanced')),
                'forest':RandomForestClassifier(n_estimators=300,min_samples_leaf=2,class_weight='balanced',random_state=cfg['seed'])}
        for name,model in models.items():
            model.fit(train,y[tr])
            pred.loc[m.index[te],name]=model.predict_proba(test)[:,1]
        split=lambda a,g:[a[g==i] for i in [0,1]]
        refs=split(train,y[tr])
        pd.DataFrame(dict(probe=x.columns[ix],normal=refs[0].mean(0),tumor=refs[1].mean(0),
                          standardized_coef=models['logistic'][-1].coef_[0],
                          importance=models['forest'].feature_importances_)).to_csv(c/f'{group}_holdout.csv',index=False)
        records=[]
        rows.extend([[group]+row for row in experiment(cfg,refs,split(test,y[te]),split(m.index[te],y[te]),records,pilot)])
        pd.DataFrame(records,columns='scenario depth method truth normal tumor estimate low high methylated unmethylated'.split()).to_csv(out/f'tumor_fraction/{group}.csv.gz',index=False)
    pred.to_csv(c/'predictions.csv')
    perf=pd.DataFrame([dict(fold=g,model=n,**measure(df.y,df[n])) for g,df in [('pooled',pred),*pred.groupby('fold')] for n in models])
    perf.to_csv(c/'metrics.csv',index=False)
    logging.info('\n%s',perf.round(3).to_string(index=False))
    sim=pd.DataFrame(rows,columns='fold scenario depth method target fraction threshold positive inconclusive MAE RMSE bias coverage width between_normal_sd'.split())
    sim.to_csv(out/'simulation/detection.csv',index=False)
    sim.drop_duplicates(['fold','scenario','depth','method','fraction']).drop(columns=['threshold','positive','inconclusive','target','between_normal_sd']).to_csv(out/'tumor_fraction/errors.csv',index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--pilot',action='store_true')
    parser.add_argument('--out',default='results')
    parser.add_argument('--config',default='configs/design.json')
    args=parser.parse_args()
    out=Path('results/pilot' if args.pilot else args.out)
    for sub in ['qc','classification','simulation','tumor_fraction','differential_methylation','figures']:
        (out/sub).mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s')
    run(args.pilot,json.loads(Path(args.config).read_text()),out)
