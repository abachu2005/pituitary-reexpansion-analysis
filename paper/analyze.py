"""Build aggregate manuscript outputs: python3 paper/analyze.py (from any directory)."""
from pathlib import Path
import hashlib
import platform
import numpy as np
import pandas as pd
import scipy
from scipy.stats import fisher_exact, norm, t as student
from docx import Document
from docx.shared import Inches, Pt
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

OUT = Path(__file__).resolve().parent
SRC = OUT.parent / 'Intraoperative Pituitary Expansion.xlsx'
D = pd.read_excel(SRC, sheet_name='1130 Pull').replace(r'^\s*$', np.nan, regex=True)
assert D.record_id.is_unique and D.mrn.notna().all() and D.mrn.is_unique
E, Y, B = 'pit_expan', 'post_presentation___4', 'presentation___5'
for c in [E,Y,B,'recurrence','tumor_type','age','gender','x','y','z','di','di_perm','gtr','csf','csi','bmi','apop','sx_length','cystic','hemorrhagic','fu_expect','fu_longterm','pre_meds','post_meds']:
    D[c]=pd.to_numeric(D[c],errors='coerce')
D['female']=D.gender.map({1:0,2:1})
D['secret']=D.tumor_type.map({1:0,2:1})
D['age10']=D.age/10
D['height10']=D.z/10
D['year']=D.sx_date.dt.year-2015
D['preRx']=(D.pre_meds!=0).where(D.pre_meds.notna()).astype(float)
approach=D.approach.str.contains('eets|endoscop',case=False,na=False)&~D.approach.str.contains('crani|sublabial|translabial',case=False,na=False)
eligible=D.secret.notna()&approach
pool=D[eligible & D.recurrence.eq(0)]
base=D[eligible & D[E].isin([0,1])]
q=pool[pool[E].isin([0,1])].copy()
assert q.groupby(E).size().tolist()==[105,105]
assert not q[Y].isna().any()
for k,src in [('steroid','HRT Change in Steroid axis'),('nonsteroid','HRT Change in Non Steroid axis')]:
    q[k]=q[src].map({'never':0,'persistent':0,'resolved':0,'de novo':1})
q['bothRx']=np.maximum(q.steroid,q.nonsteroid)
q['symRx']=q[Y]*q.bothRx
q['anysym']=q[[f'post_presentation___{j}' for j in range(1,6)]].max(axis=1,skipna=False)
q['int']=q[E]*q.secret
assert q[Y].sum()==57 and q.bothRx.notna().sum()==205
tables={}
def table(name,headers,rows):
    tables[name]=pd.DataFrame(rows,columns=headers)
def count(a,n): return f'{int(a)}/{int(n)} ({100*a/n:.1f}%)' if n else '—'
def ci(v,l,h,d=2):return f'{v:.{d}f} ({l:.{d}f}–{h:.{d}f})'
def pv(p):return '<0.001' if p<.001 else f'{p:.3f}'
def wil(a,n):
    p=a/n; z=norm.ppf(.975); r=1+z*z/n; c=(p+z*z/(2*n))/r; b=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/r
    return c-b,c+b
def effect(f,k):
    g=f.dropna(subset=[k]).groupby(E)[k].agg(['sum','count'])
    a,n=g.loc[1]; b,m=g.loc[0]; p,r=a/n,b/m; d=p-r
    l,h=wil(a,n); j,u=wil(b,m)
    rd=f'{100*d:.1f} [{100*(d-np.hypot(p-l,u-r)):.1f}, {100*(d+np.hypot(h-p,r-j)):.1f}]'
    if a*b:
        rr=p/r; se=np.sqrt(1/a-1/n+1/b-1/m);lo,hi=np.exp(np.log(rr)+np.array([-1,1])*1.96*se);rel=ci(rr,lo,hi)
    else:rel='Not estimated (zero cell)'
    return [count(a,n),count(b,m),rd,rel,fisher_exact([[a,n-a],[b,m-b]]).pvalue]
flow=[('Registry records',len(D)),('Adenoma (nonfunctioning or secreting)',D.secret.notna().sum()),('Endoscopic route; no mixed open route',eligible.sum()),('Recurrence coded no',len(pool)),('Known intraoperative re-expansion',len(q)),('Complete main model',q.height10.count())]
table('Flow',['Eligibility step','Remaining','Excluded at step'],[(k,int(n),'' if i==0 else int(flow[i-1][1]-n)) for i,(k,n) in enumerate(flow)])
rows=[]
for k,label,continuous in [('age','Age, years',1),('female','Female sex',0),('bmi','BMI, kg/m²',1),('secret','Hormone-secreting adenoma',0),('x','Tumor width, mm',1),('y','AP diameter, mm',1),('z','Tumor height, mm',1),(B,'Hormonal symptoms at presentation',0),('preRx','Any baseline hormone medication',0),('apop','Apoplexy',0),('cystic','Cystic',0),('hemorrhagic','Hemorrhagic',0),('csi','Cavernous sinus invasion',0),('sx_length','Operative duration, min',1),('gtr','Gross total resection',0),('fu_expect','Timely first follow-up flag',0),('fu_longterm','Subsequent neurosurgical follow-up',0)]:
    groups=[q[k],q.loc[q[E]==1,k],q.loc[q[E]==0,k]]
    def desc(s):
        if continuous:
            l,m,h=s.quantile([.25,.5,.75]);return f'{m:g} [{l:g}, {h:g}]'
        return count(s.sum(),s.count())
    _,a,b=groups
    den=np.sqrt((a.var()+b.var())/2) if continuous else np.sqrt((a.mean()*(1-a.mean())+b.mean()*(1-b.mean()))/2)
    rows.append([label,*map(desc,groups),f'{a.isna().sum()}/{b.isna().sum()}',f'{(a.mean()-b.mean())/den:.2f}' if den else '—'])
table('T1 Characteristics',['Characteristic','Overall','Expansion','No expansion','Missing E/no E','SMD'],rows)
outcomes=[(Y,'Hormonal symptoms (main)'),('di','Any postoperative DI'),('di_perm','DI at first follow-up'),('bothRx','New medication category'),('symRx','Symptoms plus new medication'),('csf','CSF leak, timing unspecified'),('post_presentation___1','Headache'),('post_presentation___2','Visual deficit'),('post_presentation___3','Other neurological deficit'),('post_presentation___5','Galactorrhea'),('anysym','Any recorded symptom')]
measures=[effect(q,k) for k,_ in outcomes]
# Holm stepdown over the ten displayed secondary comparisons (not the discovery search).
ps=np.array([r[-1] for r in measures[1:]]);idx=ps.argsort();holm=np.empty(len(ps));holm[idx]=np.minimum(1,np.maximum.accumulate(ps[idx]*np.arange(len(ps),0,-1)))
table('T2 Outcomes',['Outcome','Expansion','No expansion','Risk diff, pp [95% CI]','RR (95% CI)','Fisher p','Holm p*'],[[label,*row[:-1],pv(row[-1]),'—' if i==0 else pv(holm[i-1])] for i,((_,label),row) in enumerate(zip(outcomes,measures))])

cols=[E,'age10','female','secret',B,'height10']
labels={E:'Re-expansion (yes vs no)','age10':'Age (+10 years)','female':'Female vs male','secret':'Secreting vs nonfunctioning',B:'Baseline hormonal symptoms','height10':'Height (+10 mm)'}
def fit(f,k,vs):
    s=f.dropna(subset=[k]+vs);X=np.column_stack([np.ones(len(s)),s[vs].to_numpy(float)]); y=s[k].to_numpy(float)
    beta=np.zeros(X.shape[1])
    for _ in range(80):
        mu=np.exp(X@beta); bread=np.linalg.inv(X.T@(mu[:,None]*X)); delta=bread@(X.T@(y-mu));beta+=delta
        if abs(delta).max()<1e-10:break
    assert abs(delta).max()<1e-8
    u=X*(y-mu)[:,None];cov=bread@(u.T@u)@bread
    assert np.max(np.abs(X.T@(y-np.exp(X@beta))))<1e-6
    return s,beta,cov
def rrrow(b,s,crit=1.959964):
    rr,l,h=np.exp(b+np.array([0,-crit,crit])*s)
    return ci(rr,l,h)
s,beta,cov=fit(q,Y,cols)
table('T3 Main model',['Term','Adjusted RR (95% CI)','Wald p'],[[labels[k],rrrow(beta[i],np.sqrt(cov[i,i])),pv(2*norm.sf(abs(beta[i]/np.sqrt(cov[i,i]))))] for i,k in enumerate(cols,1)])
sens=[]
def sensitivity(label,f,k,vs,term=E):
    s,b,V=fit(f,k,vs); i=vs.index(term)+1;se=np.sqrt(V[i,i]);sens.append([label,len(s),int(s[k].sum()),rrrow(b[i],se),pv(2*norm.sf(abs(b[i]/se)))])
sensitivity('Main model',q,Y,cols)
sensitivity('Same complete cases, unadjusted',s,Y,[E])
sensitivity('All records, omit height',q,Y,cols[:-1])
sensitivity('No baseline hormonal symptoms',q[q[B]==0],Y,[v for v in cols if v!=B])
sensitivity('Exact single surgical attempt, regardless of recurrence',base[base.sx_n.astype(str)=='1'],Y,cols)
sensitivity('Include recurrence-coded yes/unknown',base,Y,cols)
sensitivity('Documented timely first visit',q[q.fu_expect==1],Y,cols)
sensitivity('Further adjustment for baseline hormone medication',q,Y,cols+['preRx'])
ops=q.surgeon.fillna('Unknown');ops=ops.where(ops.map(ops.value_counts())>=10,'Other')
op=pd.get_dummies(ops,drop_first=True,dtype=float);op.columns=[f'op{i}' for i in range(op.shape[1])]
sensitivity('Add surgeon group and surgery year',q.join(op),Y,cols+['year',*op.columns])
# Missing-height sensitivity: Gaussian posterior predictive mean matching with 5 donors.
rng=np.random.default_rng(20261216)
aux=q[[E,Y,B,'female','secret','age10','year']].copy()
for k in ['x','y']:
    aux[k]=q[k].fillna(q[k].median());aux[k+'_missing']=q[k].isna().astype(float)
aux=aux.loc[:,aux.nunique()>1]; A=np.column_stack([np.ones(len(q)),aux]); obs=q.z.notna().to_numpy()
Ao=A[obs]; z=q.loc[obs,'z'].to_numpy(); v=np.linalg.pinv(Ao.T@Ao); bh=np.linalg.lstsq(Ao,z,rcond=None)[0];res=z-Ao@bh
est=[];var=[]
for _ in range(50):
    sigma2=res@res/rng.chisquare(len(z)-np.linalg.matrix_rank(Ao));draw=rng.multivariate_normal(bh,sigma2*v)
    donors=np.argsort(abs((A[~obs]@draw)[:,None]-(Ao@bh)[None,:]),axis=1)[:,:5]
    tmp=q.copy();tmp.loc[~obs,'height10']=z[donors[np.arange(len(donors)),rng.integers(0,5,len(donors))]]/10
    _,bm,vm=fit(tmp,Y,cols);est.append(bm[1]);var.append(vm[1,1])
between=np.var(est,ddof=1)*1.02;within=np.mean(var);se=np.sqrt(within+between);df=49*(1+within/between)**2;bb=np.mean(est)
sens.append(['Height imputed (50 datasets)',len(q),int(q[Y].sum()),rrrow(bb,se,student.ppf(.975,df)),pv(2*student.sf(abs(bb/se),df))])
table('S1 Sensitivities',['Symptom model','N','Events','RR (95% CI)','p'],sens)
sec=[]
for k,label in [('di','Any postoperative DI'),('bothRx','New medication category'),('symRx','Symptoms plus new medication')]:
    vs=cols if k=='symRx' else [v for v in cols if v!=B]
    z,b,V=fit(q,k,vs);se=np.sqrt(V[1,1]);sec.append([label,len(z),int(z[k].sum()),rrrow(b[1],se),pv(2*norm.sf(abs(b[1]/se)))])
table('S2 Secondary models',['Outcome','N','Events','Adjusted RR (95% CI)','Nominal p'],sec)
strata=[]
for k,label in [(Y,'Hormonal symptoms'),('di','Any DI')]:
    _,b,V=fit(q,k,[E,'secret','int']);p=pv(2*norm.sf(abs(b[3]/np.sqrt(V[3,3]))))
    for t,name in [(0,'Nonfunctioning'),(1,'Secreting')]:
        a=effect(q[q.secret==t],k);strata.append([label,name,a[0],a[1],a[3],p])
for cohort,label in [(q[q[B]==0],'Absent at presentation'),(q[q[B]==1],'Present at presentation')]:
    a=effect(cohort,Y);strata.append(['Hormonal symptoms',label,a[0],a[1],a[3],'—'])
table('S3 Subgroups',['Outcome','Stratum','Expansion','No expansion','Crude RR (95% CI)','Interaction p¹'],strata)
miss=pool[pool[E].isna()]; nmiss=len(miss); npos=int(miss[Y].sum()); assert miss[Y].notna().all()
bounds=[]
for a,c,label in [(0,nmiss-npos,'Minimum crude RR'),(npos,0,'Maximum crude RR')]:
    ev1,ev0=38+a,19+npos-a;n1,n0=105+a+c,105+nmiss-a-c
    bounds.append([label,count(ev1,n1),count(ev0,n0),round((ev1/n1)/(ev0/n0),2)])
table('S4 Exposure bounds',['Missing exposure allocation','Expansion','No expansion','Crude RR'],bounds)
follow=[]
for label,f in [('Main cohort',q),('Complete height',s),('Missing height',q[q.z.isna()]),('Missing expansion, otherwise eligible',miss)]:
    follow.append([label,len(f),count(f[Y].sum(),len(f)),count(f.fu_expect.sum(),f.fu_expect.count()),count(f.fu_longterm.sum(),f.fu_longterm.count())])
table('S5 Completeness',['Subset','N','Hormonal symptoms','Timely first visit','Later neurosurgery visit'],follow)
rx=[]
for k,src in [('Steroid','HRT Change in Steroid axis'),('Non-steroid','HRT Change in Non Steroid axis')]:
    for pre,pos,neg,label in [('off','de novo','never','initiated'),('on','resolved','persistent','stopped')]:
        f=q[q[src].isin([pos,neg])].copy();f['transition']=(f[src]==pos).astype(int); a=effect(f,'transition');rx.append([k,'Baseline '+pre+': '+label,*a[:2],a[3]])
table('S6 Medication transitions',['Category','Risk set','Expansion','No expansion','Crude RR (95% CI)'],rx)
refs=[
('Staartjes et al. Intraoperative unfolding and postoperative pruning. Intraoperative MRI and 6-week/1-year endocrine evaluation distinguish unfolding from later volume loss.','https://doi.org/10.1007/s12020-018-1758-2'),
('Cho et al. Serial re-expansion and endocrine recovery. Three-month MRI recovery is a different exposure and estimand.','https://doi.org/10.1016/j.wneu.2016.03.050'),
('Endocrine function and gland volume after endoscopic surgery for nonfunctional macroadenomas. Prior intervention, age, sex, and tumor size informed cohort and covariate choices.','https://doi.org/10.3171/2018.5.jns181054'),
('Prospective multicenter study of gland recovery after endoscopic surgery. Six-month endocrine testing and at-risk axis denominators motivated separation of symptoms, medication, and adjudicated deficit.','https://thejns.org/view/journals/j-neurosurg/133/6/article-p1732.xml'),
('Pituitary stalk stretch predicts postoperative DI. Posterior pituitary outcomes warrant separate reporting.','https://doi.org/10.1227/ons.0000000000000501'),
('STROBE cohort checklist. Flow, missingness, effect estimates and sensitivity reporting.','https://www.strobe-statement.org/download/strobe-checklist-cohort-studies-pdf/'),
('Zou. Modified Poisson regression for binary outcomes.','https://doi.org/10.1093/aje/kwh090')]
notes={
'Flow':'Sequential exclusions, not overlapping counts. “Tumor recurred?” is the dictionary wording; this does not prove prior recurrence at the index operation.',
'T1 Characteristics':'Median [Q1, Q3] or events/available (%). Signed standardized mean differences (SMD) use means and pooled SD or proportions and pooled binary variance. Operative and follow-up variables are descriptive only.',
'T2 Outcomes':'Available-case risks. RD: Newcombe hybrid Wilson 95% CI (percentage points); RR: log/Katz 95% CI; two-sided Fisher exact p. *Holm correction over the ten secondary rows only, not the historical search. Zero-event cells retain RD and Fisher p; no finite log-RR interval reported.',
'T3 Main model':f'{len(s)} complete cases, {int(s[Y].sum())} events. Individual-level robust Poisson regression (HC0). Coefficients other than expansion describe adjustment terms, not causal effects.',
'S1 Sensitivities':'Same covariates as main unless stated; baseline-negative analysis omits baseline status. Surgeon categories <10 pooled; year linear. Multiple imputation assumes missing at random given included variables; does not correct for unmeasured confounding.',
'S2 Secondary models':'Age, sex, secretory status, height and expansion; symptom-plus-medication model also includes baseline symptoms. Exploratory; p-values not adjusted.',
'S3 Subgroups':'¹Unadjusted multiplicative expansion × tumor type interaction from robust Poisson regression; one test per outcome, repeated across strata. No multiplicity correction. Baseline and postoperative symptom items are similar, not identical.',
'S4 Exposure bounds':f'All {nmiss} otherwise eligible patients with unknown expansion ({npos} symptom-positive) assigned by outcome to minimize or maximize the crude risk ratio. Deterministic bounds, not sampling confidence intervals.',
'S5 Completeness':'Attendance flags, not elapsed follow-up time. The export does not supply a common symptom assessment date.',
'S6 Medication transitions':'A transition in the registry category is not proof of a persistent new axis deficit. Denominator is restricted to those at risk of the specified transition.'}
with pd.ExcelWriter(OUT/'manuscript_tables.xlsx',engine='openpyxl') as writer:
    for name,df0 in tables.items():
        df0.to_excel(writer,sheet_name=name,index=False);ws=writer.sheets[name];ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
        for c in ws[1]:c.font=Font(bold=True,color='17405F')
        for i,k in enumerate(df0,1):ws.column_dimensions[get_column_letter(i)].width=min(75,max(len(k),df0[k].astype(str).str.len().max())+3)
        ws.cell(len(df0)+3,1,notes[name])
doc=Document();sec0=doc.sections[0];sec0.left_margin=sec0.right_margin=Inches(.65)
doc.add_heading('Intraoperative pituitary re-expansion and postoperative hormonal symptoms',0)
doc.add_paragraph('Retrospective adenoma cohort | Statistical methods, results and manuscript tables | Internal author draft')
doc.add_heading('Statistical methods',1)
doc.add_paragraph('We analyzed one record per patient from the 1130 Pull registry sheet. All eligible records were used; the sample was not determined by a prospective power calculation. Inclusion required nonfunctioning or hormone-secreting adenoma, an endoscopic approach, a negative registry recurrence flag, and a known binary intraoperative re-expansion observation. Operative approach text had to contain “EETS” or “endoscop” and not “crani”, “sublabial”, or “translabial”. Records can describe multiple operations; restriction to an explicitly coded single attempt was examined separately. Groups were neither sampled to equal size nor matched.')
doc.add_paragraph('The main outcome, selected after initial exploratory analyses, was the binary “hormonal change symptoms” item after the last operation (post_presentation___4). Its baseline counterpart was “other hormonal change symptoms” at initial presentation (presentation___5), not the baseline galactorrhea item. Secondary endpoints included postoperative DI, DI recorded at first follow-up, and transitions into a steroid or non-steroid medication category. Medication and symptom flags can describe the same clinical event. No common outcome time horizon, biochemical adjudication or persistent treatment requirement was assumed.')
doc.add_paragraph('We summarized baseline and operative characteristics by exposure, using available denominators and standardized differences. For binary outcomes we estimated absolute risk differences and risk ratios with 95% intervals. Main adjustment used modified Poisson regression with individual-level sandwich variance, including age, sex, adenoma secretory status, preoperative tumor height, and baseline hormonal symptoms. The covariates address differences in case mix, mass effect and pre-existing symptom burden; they were not selected by univariate significance. Age and height entered linearly per 10 units. Postoperative events were not treated as baseline confounders. All tests were two-sided. Intervals and nominal p-values do not account for selection of the main endpoint from the prior exploration.')
doc.add_paragraph('Missing outcomes were excluded only from the relevant analysis. The main model used complete covariates; height was the only incomplete main covariate. We repeated the analysis without height, and with 50 imputations of height using five-nearest-donor predictive mean matching and Rubin pooling on the log-RR scale. The imputation model included exposure, outcome, baseline symptoms, sex, tumor type, age, surgical year and the two other tumor dimensions (median-filled auxiliary values plus missingness flags). We tested sensitivity to exposure missingness, cohort restrictions, baseline hormone medications, follow-up attendance, surgeon group and operating year. Subgroup comparisons used multiplicative interaction terms; no power claim is made for interactions.')
doc.add_heading('Results',1)
doc.add_paragraph(f'Of {len(D)} registry patients, {len(pool)} met the diagnosis, approach, and recurrence criteria; {nmiss} lacked recorded expansion. Among the 210 included (surgery years 2007–2023), 105 had re-expansion. Nonfunctioning tumors were more frequent with expansion (84/105 vs 56/105), and median tumor height was greater (20 vs 17 mm). The two groups had 57 postoperative hormonal symptom events in total.')
doc.add_paragraph(f'Postoperative hormonal symptoms occurred in 38/105 (36.2%) versus 19/105 (18.1%); crude RR {measures[0][3]}, risk difference {measures[0][2]} percentage points. Among 187 complete cases, adjusted RR was {sens[0][3]} (p={sens[0][4]}). With imputed height, adjusted RR was {sens[-1][3]}. Among patients without hormonal symptoms documented at presentation, postoperative symptoms occurred in 25/79 versus 8/66; adjusted RR {sens[3][3]}.')
doc.add_paragraph(f'Any postoperative DI occurred in 31/105 versus 21/105; crude RR {measures[1][3]}. The adjusted estimate was {tables["S2 Secondary models"].iloc[0,3]}. New hormone medication categories occurred in 49/102 versus 43/103; crude RR {measures[3][3]}. Of 56 symptomatic patients with classified medication data, 45 had a new medication category; the joint endpoint occurred in 30/102 versus 15/103. Neither medication use nor first-follow-up DI establishes permanent dysfunction.')
doc.add_heading('Interpretation and items for author sign-off',1)
doc.add_paragraph('Re-expansion was associated with documented postoperative hormonal symptoms. These data do not establish that expansion damages the gland, predicts an individual outcome, or causes lasting hypopituitarism. Residual confounding by gland compression, tumor anatomy or operative manipulation, differential documentation, and variable follow-up remain possible. Greater clinical detail on the symptom-positive records would materially improve interpretability.')
doc.add_paragraph('Before submission, confirm the sampling frame and site(s), recurrence timing relative to index surgery, how expansion and symptoms were recorded, symptom types and observation window, local perioperative steroid protocols, and ethics/consent determination. Provide clinical follow-up duration if source dates are available. Two patients had first-follow-up DI marked yes despite initial postoperative DI marked no; report these endpoints independently until timing is adjudicated. No chart-level reclassification was performed.')
for name,df0 in tables.items():
    doc.add_page_break();doc.add_heading(name,1);doc.add_paragraph(notes[name]);tab=doc.add_table(rows=1,cols=len(df0.columns));tab.style='Light Shading Accent 1'
    for cell,k in zip(tab.rows[0].cells,df0.columns):cell.text=k
    for row in df0.itertuples(index=False,name=None):
        for cell,v0 in zip(tab.add_row().cells,row):cell.text=str(v0)
    for row in tab.rows:
        for cell in row.cells:
            for p0 in cell.paragraphs:
                for run in p0.runs:run.font.size=Pt(8)
doc.add_page_break();doc.add_heading('Literature and reproducibility',1)
for citation,url in refs:doc.add_paragraph(citation+' '+url)
doc.add_paragraph(f'Run: python3 paper/analyze.py. Python {platform.python_version()}, NumPy {np.__version__}, pandas {pd.__version__}, SciPy {scipy.__version__}. Imputation seed 20261216. Source workbook SHA-256: {hashlib.sha256(SRC.read_bytes()).hexdigest()}. Outputs contain only aggregate data.')
doc.save(OUT/'statistical_report.docx')
for k in ['Flow','T2 Outcomes','T3 Main model','S1 Sensitivities','S4 Exposure bounds']:print(k,'\n',tables[k].to_string(index=False))
