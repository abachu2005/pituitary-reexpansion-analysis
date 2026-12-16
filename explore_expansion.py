"""Aggregate-only exploratory analysis. Run with python3 explore_expansion.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm

d = pd.read_excel(Path(__file__).with_name('Intraoperative Pituitary Expansion.xlsx'), sheet_name='1130 Pull')
e, y, b, t = 'pit_expan', 'post_presentation___4', 'presentation___5', 'tumor_type'
for col in [e,y,b,t,'age','gender','di','di_perm','x','y','z','csf','recurrence','shift_angle','ang_after1year']:
    d[col] = pd.to_numeric(d[col], errors='coerce')
d['secret'] = (d[t] == 2).astype(int)
d['height'] = d.z
d['age10'] = d.age / 10
d['size10'] = d.height / 10
approach = d.approach.str.contains('eets|endoscop', case=False, na=False)
approach &= ~d.approach.str.contains('crani|sublabial|translabial', case=False, na=False)
base = d[d[e].notna() & d[t].isin([1,2]) & approach].copy()
q = base[base.recurrence == 0].copy()
def binary(s, yes): return s.isin(yes).astype(float).where(s.notna())
for col,src in [('steroid','HRT Change in Steroid axis'),('nonsteroid','HRT Change in Non Steroid axis')]:
    q[col] = binary(q[src], ['de novo'])
q['newmed'] = q[['steroid','nonsteroid']].max(axis=1,skipna=False)
print('Restricted groups',q.groupby([e,t]).size().to_dict())
def risks(frame, outcome):
    g=frame.dropna(subset=[outcome]).groupby(e)[outcome].agg(['sum','count'])
    a,n=g.loc[1]; c,m=g.loc[0]
    if min(a,c)>0:
        rr=(a/n)/(c/m); ci=np.exp(np.log(rr)+np.array([-1,1])*1.96*np.sqrt(1/a-1/n+1/c-1/m))
    else: rr,ci=np.nan,[np.nan,np.nan]
    print(outcome, f'{a:g}/{n:g} vs {c:g}/{m:g}; RR {rr:.2f} [{ci[0]:.2f},{ci[1]:.2f}]; Fisher {fisher_exact([[a,n-a],[c,m-c]]).pvalue:.4g}')
for k in [b,y,'di','di_perm','newmed','csf','post_presentation___1','post_presentation___2','post_presentation___3']:risks(q,k)
for name,sub in [('baseline negative',q[q[b]==0]),('NF baseline negative',q[(q[b]==0)&(q[t]==1)]),('secreting baseline negative',q[(q[b]==0)&(q[t]==2)]),('no DI',q[q.di==0]),('including recurrence',base),('single surgical attempt',base[base.sx_n.astype(str)=='1'])]:
    print(name);risks(sub,y)
print('DI and symptom overlap',pd.crosstab(q.di,q[y]).to_dict())
print('medication and symptom overlap',pd.crosstab(q.newmed,q[y]).to_dict())
print('anatomy by expansion',q.groupby(e)[['height','age','shift_angle','ang_after1year']].agg(['count','median']).to_string())
print('baseline hormone symptom / tumor class',pd.crosstab(q[b],q[t]).to_dict())
# Modified Poisson log-link, individual-level HC0 sandwich covariance.
def model(frame,outcome,cols,term):
    z=frame.dropna(subset=[outcome]+cols)
    X=np.column_stack([np.ones(len(z)),z[cols].astype(float)])
    v=z[outcome].to_numpy(float); beta=np.zeros(X.shape[1])
    for _ in range(100):
        mu=np.exp(X@beta); bread=np.linalg.inv(X.T@(mu[:,None]*X))
        delta=bread@(X.T@(v-mu)); beta+=delta
        if np.abs(delta).max()<1e-10:break
    assert np.abs(delta).max()<1e-8
    u=X*(v-mu)[:,None]; cov=bread@(u.T@u)@bread
    i=1+cols.index(term);s=np.sqrt(cov[i,i]);v=beta[i]
    print(outcome,term,len(z),int(z[outcome].sum()),np.exp(v+np.array([0,-1.96,1.96])*s).round(3),'p',round(2*norm.sf(abs(v/s)),4))
for sub,cols in [(q,[e,'secret',b,'gender','age10','size10']),(q[q[b]==0],[e,'secret','gender','age10','size10']),(base,[e,'secret',b,'gender','age10','size10'])]:
    model(sub,y,cols,e)
for outcome in ['di','newmed']:
    model(q,outcome,[e,'secret','gender','age10','size10'],e)
q['interaction']=q[e]*q.secret
model(q,'di',[e,'secret','interaction'],'interaction')
q['symptoms_and_newmed']=q[y]*q.newmed
risks(q,'symptoms_and_newmed')
for flag in [1,0]:
    print('medication change by symptom flag',flag);risks(q[q[y]==flag],'newmed')
print('surgery years', q.sx_date.dt.year.min(),q.sx_date.dt.year.max())
q['year']=q.sx_date.dt.year-2015
# Case-mix sensitivity; pool operator categories with fewer than ten cases.
s=q.surgeon.fillna('not recorded')
ops=pd.get_dummies(s.where(s.map(s.value_counts())>=10,'other'),drop_first=True,dtype=float)
ops.columns=['operator'+str(i) for i in range(ops.shape[1])]
model(q.join(ops),y,[e,'secret',b,'gender','age10','size10','year',*ops.columns],e)
