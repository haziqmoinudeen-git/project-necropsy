"""Independent reimplementation of Anvi'o v8 pathwise metric: mean of per-step fractions, max over paths."""
from pathlib import Path
from functools import lru_cache
import itertools,re,pandas as pd,numpy as np
import sys
supplements, definitions, output = map(Path, sys.argv[1:4])
x = pd.read_table(supplements / "MOESM4.tsv").set_index("KEGG_ko")
d = pd.read_table(supplements / "MOESM6.tsv")
q = pd.read_table(definitions)
defs = q.set_index("module").definition.dropna().to_dict()
def split(s,delims):
 depth=0;st=0;parts=[];separators=[]
 for i,ch in enumerate(s):
  if ch=='(':depth+=1
  elif ch==')':depth-=1
  elif depth==0 and ch in delims:parts.append(s[st:i]);separators.append(ch);st=i+1
 assert depth==0;parts.append(s[st:]);return parts,separators
@lru_cache(None)
def paths(s):
 s=s.strip(); assert s
 if s.startswith('(') and s.endswith(')'):
  depth=0;all_outer=True
  for i,c in enumerate(s):
   depth+=(c=='(')-(c==')')
   if depth==0 and i<len(s)-1:all_outer=False;break
  if all_outer:return paths(s[1:-1])
 if s=='--':return ((('--',),),)
 if re.fullmatch(r'[KM]\d{5}',s):return (((s,),),)
 if re.fullmatch(r'-[KM]\d{5}',s):return ((),)
 a,_=split(s,',')
 if len(a)>1:return tuple(itertools.chain.from_iterable(paths(k) for k in a))
 a,_=split(s,' ');a=[k for k in a if k]
 if len(a)>1:
  sequences=[paths(k) for k in a];n=np.prod([len(j) for j in sequences],dtype=float)
  if n>100000:raise ValueError('path cap')
  return tuple(tuple(itertools.chain.from_iterable(z)) for z in itertools.product(*sequences))
 a,sep=split(s,'+-')
 if len(a)>1:
  inputs=[k for j,k in enumerate(a) if k and (j==0 or sep[j-1]!='-')];parts=[paths(k) for k in inputs];res=[]
  for choice in itertools.product(*parts):
   # Each complex component must be single KO step. Keep as one step with fractional subunit completeness.
   found=[k for part in choice for step in part for k in step];res.append((tuple(found),))
  return tuple(res)
 raise ValueError('unparsed '+s)

def score(module,selected,seen=()):
 if module not in defs or module in seen:return np.nan
 allpaths=paths(defs[module]);values=[]
 for p in allpaths:
  steps=[]
  for group in p:
   if len(group)==1 and group[0].startswith('M'):steps.append(score(group[0],selected,(*seen,module)))
   else:steps.append(sum(g in selected for g in group)/len(group))
  values.append(np.mean(steps) if steps else np.nan)
 return np.nanmax(values) if np.isfinite(values).any() else np.nan
rows=[]
columns=[('possible_anivo.csv',.5,False),('possible_ws_anivo.csv',.5,True),('probable_anivo.csv',.75,False),('probable_ws_anivo.csv',.75,True)]
for r in d.itertuples(index=False,name=None):
 m=r[0];row={'module':m}
 for idx,(key,t,domain) in enumerate(columns):
  selected=x.constrained_median>=t
  if domain:selected &= (x.arc_domain_prop>=.01)&(x.bac_domain_prop>=.01)
  try:pred=score(m,set(x.index[selected]))
  except Exception as err:pred=np.nan;row['error']=str(err)
  row['published_'+key]=r[4+idx];row['replay_'+key]=pred;row['match_'+key]=bool(np.isclose(pred,r[4+idx],atol=1e-10,rtol=0))
 row['all_four_match']=all(row['match_'+key] for key,_,_ in columns);rows.append(row)
f=pd.DataFrame(rows);f.to_csv(output/'pathway-replay.tsv',sep='\t',index=False);print('exact 4 score matches',f.all_four_match.sum(),'/',len(f));print(f[f.module.isin(['M00157','M00159','M00422','M00377','M00579','M00618','M00531'])].to_string(index=False));
mlrows=[]
for m in d.module:
 for key,t,domain in columns:
  selected=x.ML_median>=t
  if domain:selected &= (x.arc_domain_prop>=.01)&(x.bac_domain_prop>=.01)
  try:pred=score(m,set(x.index[selected]))
  except Exception:pred=np.nan
  mlrows.append((m,t,domain,pred))
pd.DataFrame(mlrows,columns=['module','threshold','domain_filter','ML_pathwise_replay']).to_csv(output/'ml-pathway-replay.tsv',sep='\t',index=False)
