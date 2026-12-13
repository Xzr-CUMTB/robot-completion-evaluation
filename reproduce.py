"""Reconstruct the submitted tables and the principal revised contrasts on CPU."""
import argparse,csv,gzip,json,hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import beta
from tables import rebuild_tables,decode

def check(ok,name):
    if not ok: raise ValueError(name)

def validate(root):
    with (root/'index.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            p=(root/r['file']).resolve()
            check(p.is_relative_to(root.resolve()) and p.stat().st_size==int(r['bytes']),p)
            with p.open('rb') as b:check(hashlib.file_digest(b,'sha256').hexdigest()==r['sha256'],p)

def export(x,d,key='data'):
    if isinstance(x,pd.Series): x=x.to_frame()
    if isinstance(x,pd.DataFrame):
        x.to_csv(d/(key+'.csv'));return
    if isinstance(x,np.ndarray):
        if x.dtype.hasobject: return export(x.tolist(),d,key)
        np.save(d/(key+'.npy'),x,allow_pickle=False);return
    if isinstance(x,(dict,list,tuple)):
        it=list(x.items()) if isinstance(x,dict) else list(enumerate(x))
        if any(isinstance(v,(dict,list,tuple,np.ndarray,pd.DataFrame,pd.Series)) for k,v in it):
            (d/(key+'.keys.json')).write_text(json.dumps([str(k) for k,v in it]),'utf8')
            for j,(k,v) in enumerate(it):export(v,d,key+'_'+str(j))
            return
    (d/(key+'.json')).write_text(json.dumps(x,default=str),'utf8')

def first(q,z):
    y=q.CURRENT.to_numpy(bool)
    hit=np.flatnonzero(z)
    label='N' if not hit.size else ('V' if y[hit[0]] else 'F')
    return label,float(z[~y].mean()) if (~y).any() else np.nan

def analyze(root,out):
    read=lambda k,**kw:pd.read_csv(root/k,float_precision='round_trip',**kw)
    out.mkdir(parents=True,exist_ok=False)
    rebuild_tables(root/'historical',out)
    for i in range(3,16):
        folder=out/f'Fig{i:02}';folder.mkdir()
        x=decode(json.loads(gzip.decompress((root/f'historical/plot{i:02}.json.gz').read_bytes())))
        check(len(x)>0,folder);export(x,folder)
    results={}
    cal=read('analysis/CAL_QUERIES.csv')
    maxima=cal[cal.CURRENT==0].groupby('parent').score.max().sort_values()
    cut=float(maxima.iloc[95])
    seal=json.loads((root/'calibration/SEAL.json').read_text())
    check(cut==seal['q']==.97265625 and len(maxima)==100 and (maxima==cut).sum()==2,'calibration')
    ev=read('analysis/EVAL_QUERIES.csv');pol=read('analysis/POL_QUERIES.csv')
    check(set(ev.parent).isdisjoint(maxima.index),'overlap')
    check({k[3:] for k in pol[pol.task=='B'].parent}==set(ev.parent.unique()[:20]),'pairs')
    results['rank_96']=cut
    for label,df,threshold,counts in [('B0',ev,.6,[46,8,6]),('transport',ev,.92578125,[8,17,35]),('calibrated',ev,cut,[3,0,57]),('ACT',ev[ev.parent.isin(ev.parent.unique()[:20])],.6,[15,3,2]),('Smol_B',pol[pol.task=='B'],.6,[9,10,1]),('Smol_D',pol[pol.task=='D'],.6,[20,0,0])]:
        data=[];lags=[];ever=0;cross=0
        with np.load(root/('analysis/'+('POL' if label.startswith('Smol') else 'EVAL')+'_REFERENCE.npz')) as a:
            for k,g in df.groupby('parent'):
                check(g.step.tolist()==list(range(28,301,4)),k)
                y=a[k+'_Y'].astype(bool)
                check(np.array_equal(y[25*g.step.values],g.CURRENT),k)
                z=g.score.to_numpy()>threshold
                data.append(first(g,z));ever+=int(y.any());cross+=int((z & ~g.CURRENT.to_numpy(bool)).any())
                if data[-1][0]=='V':lags.append(float(g.time_s.values[z][0]-np.argmax(y)/500))
        n=[sum(r[0]==s for r in data) for s in 'FVN']
        check(n==counts,label)
        fpr=float(np.mean([v for _,v in data]))
        results[label]=dict(FVN=n,FPR=fpr,gap_pp=100*(n[0]/len(data)-fpr),ever=ever,negative_path_exceed=cross,
          median_s=float(np.median(lags)) if lags else None,mean_s=float(np.mean(lags)) if lags else None)
    results['upper95']=float(beta.ppf(.95,4,57))
    src=read('controlled/dyn_queries.csv')
    rob=read('robust/ROBUST_QUERIES.csv')
    yref=np.load(root/'controlled/physical_reference.npz')
    scores=[]
    for chunk in [src,rob[rob.condition!='Q5']]:
        for (parent,model,c),q in chunk.groupby(['parent','model','condition']):
            if c=='MOVE':y=np.load(root/f'robust/evidence/{parent}.npz')['MOVE_Y'].astype(bool)
            else:y=yref[parent+'_Y'].astype(bool)
            idx=q.step.to_numpy(int)*25
            z=q.score.to_numpy()>.6 if model=='Robometer' else q.score.to_numpy()==5
            check(np.array_equal(y[idx],q.CURRENT) and np.array_equal(z,q.positive),parent)
            cls,rate=first(q,z)
            pos=np.repeat(z,np.diff(np.r_[idx,len(y)-1]));u=y[idx[0]:-1]
            edges=np.diff(y.astype(int));starts=np.where(edges==1)[0]+1;ends=np.where(edges==-1)[0]+1
            wins=[(a,b) for a,b in zip(starts,ends) if b>a]
            scores.append(dict(parent=parent,task=parent[0],model=model,condition=c,outcome=cls,FPR=rate,
              FPE=pos[~u].mean() if (~u).any() else np.nan,low=1-pos[u].mean() if u.any() else np.nan,
              windows=len(wins),hits=sum(int(z[(idx>=a)&(idx<b)].any()) for a,b in wins)))
    t=pd.DataFrame(scores)
    t.to_csv(out/'paired_readouts.csv',index=False)
    for key,g in t[t.condition=='Q10'].groupby(['task','model']):
        n=[int((g.outcome==l).sum()) for l in 'FVN']
        check(g.hits.sum()==g.windows.sum()==10 and len(g)==30,key)
        results[' '.join(key)]=dict(FVN=n,FPE=g.FPE.mean(),window_false=int(((g.windows==1)&(g.outcome=='F')).sum()))
    check(results['B Robometer']['window_false']==0 and results['B RoboReward']['window_false']==10,'common support')
    contrasts=[]
    for (task,model,c),group in t.groupby(['task','model','condition']):
        if c=='Q10':continue
        ref='Q10' if c=='Q5' else 'Q5'
        b=t.query('task==@task and model==@model and condition==@ref').set_index('parent')
        for metric in ['FPE','low']:
            v=(group.set_index('parent')[metric]-b[metric]).dropna()*100
            contrasts.append([task,model,c,ref,metric,len(v),v.mean()])
    changes=pd.DataFrame(contrasts,columns=['task','model','condition','base','metric','n','pp'])
    changes.to_csv(out/'conditions.csv',index=False)
    for row in read('panels/Fig05/exposure_estimates.csv').itertuples():
        r=changes[(changes.task==row.task)&(changes.model==row.model)&(changes.condition==row.right)&(changes.metric==row.metric.lower().replace('fpe','FPE'))].iloc[0]
        check(r.n==row.eligible and np.isclose(r.pp,row.mean_pp,atol=1e-7),row)
    stop=read('stop/STOP_OUTCOMES.csv')
    traces=read('stop/STOP_SUFFICIENT.csv.gz',dtype=str).set_index(['branch_id','arm'])
    effects=[]
    for row in stop[stop.eligibility=='complete'].itertuples():
        h,c=[traces.loc[(row.branch_id,k),'CURRENT'] for k in ('hold','continue')]
        delta=(h[:-1].count('1')-c[:-1].count('1'))/10
        check(np.isclose(delta,row.paired_duration_fraction*100),row.branch_id)
        effects.append([row.split,row.rule,row.branch_id,delta,c[-1],h[-1]])
    f=pd.DataFrame(effects,columns=['split','rule','pair','delta_pp','continue_end','hold_end'])
    check(f.pair.nunique()==122 and len(f)==123,'stop')
    f.to_csv(out/'stop_pairs.csv',index=False)
    for name,expected in [('B0',-61.33),('P_k8',7.22)]:
        v=f[(f.split=='HOLDOUT23')&(f.rule==name)]
        results['hold_'+name]=v.delta_pp.mean()
        check(round(v.delta_pp.mean(),2)==expected,name)
    (out/'estimates.json').write_text(json.dumps(results,indent=2,allow_nan=False),'utf8')
    def equal(a,b):
        if isinstance(a,dict):return a.keys()==b.keys() and all(equal(a[k],b[k]) for k in a)
        if isinstance(a,float):return np.isclose(a,b,atol=1e-10,rtol=1e-10)
        return a==b
    check(equal(results,json.loads(Path(__file__).with_name('expected.json').read_text('utf8'))),'reference estimates')
    for key,labs in [('CAL_EVAL',['B0','transport','calibrated']),('POL_POLICY',['ACT','Smol_B','Smol_D'])]:
        for label,row in zip(labs,read('analysis/'+key+'.csv').itertuples(),strict=True):
            rec=results[label]
            check([row.F,row.V,row.N]==rec['FVN'] and np.isclose(row.FPR_point,rec['FPR']*100) and np.isclose(row.gap_pp_point,rec['gap_pp']),label)
            for k in ['median_s','mean_s']:
                check(np.isclose(getattr(row,k),np.nan if rec[k] is None else rec[k],equal_nan=True),k)
    plan=read('stop/STOP_PLAN_ACCOUNT.csv')
    check(plan.actual_pair.value_counts().to_dict()=={'complete':122,'short':12,'failed_prefix':5} and plan.hold_dispatched.sum()==134,'account')
    a=read('panels/S8/RAW_AGREEMENT.csv').query('group=="all"').pivot(index='A',columns='B',values='count').to_numpy()
    n=int(a.sum());p=np.trace(a)/n;e=a.sum(0)@a.sum(1)/n**2
    check(n==142 and np.trace(a)==125 and round((p-e)/(1-e),3)==.734,'agreement')
    edges=read('controlled/REFERENCE_RESOLUTION_COMPARISON.csv')
    check(edges[['coarse_flips','fine_flips','coarse_windows','fine_windows','coarse_unobserved']].sum().tolist()==[30,300,16,151,109],'reference')
    service=read('controlled/STREAMING_TIMING_SUMMARY.csv')
    check(service[['scheduled','within_horizon_parsed','late']].sum().tolist()==[1308,690,14],'service')
    q=src.query('parent=="B04" and condition=="Q10" and model=="RoboReward"')
    t0=int(q[q.positive==1].step.min())*25
    entry,leave=np.flatnonzero(np.diff(yref['B04_Y'].astype(int)))+1
    clear=int(q[(q.step*25>=leave)&(q.positive==0)].step.min())*25
    check([t0,entry,leave,clear]==[2900,3440,5001,6150],'B04')
    print('Verified B04, event resolution, replay counts, command accounting, rate estimates and aggregate agreement.')
    print('Reproduced 13 historical numerical figure inputs, 72 paired contrasts, 122 stop pairs, calibration and policy estimates.')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('numeric',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    check(__debug__,'Run without -O')
    validate(args.numeric)
    analyze(args.numeric,args.output)
