"""Monotone Boolean architecture bounds; finite certificate packing and read-once recursion."""
import re,itertools
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
class TooLarge(Exception):pass

def gate(op,children):
 flat=[]
 for c in children:
  if isinstance(c,tuple) and c[0]==op:flat.extend(c[1:])
  else:flat.append(c)
 flat=list(dict.fromkeys(flat))
 if not flat:return 'TRUE' if op=='AND' else 'FALSE'
 if len(flat)==1:return flat[0]
 return (op,*flat)

def parse(s,defs=None,seen=()):
 # KEGG comma alternative, whitespace/plus conjunction, hyphen optional. -- unspecified step -> unknown.
 tokens=re.findall(r'[KM]\d{5}|--|[(),+\-]',s);assert re.sub(r'[KM]\d{5}|--|[(),+\-]|\s','',s)==''
 pos=0
 def expression():
  nonlocal pos
  alternatives=[]; conjunction=[]
  while pos<len(tokens) and tokens[pos]!=')':
   tok=tokens[pos];pos+=1
   if tok==',': alternatives.append(gate('AND',conjunction));conjunction=[];continue
   if tok=='+':continue
   optional=tok=='-'
   if optional:tok=tokens[pos];pos+=1
   if tok=='(':
    child=expression();assert tokens[pos]==')';pos+=1
   elif tok.startswith('M'):
    child=parse(defs[tok],defs,(*seen,tok)) if defs and tok in defs and tok not in seen else 'UNKNOWN_'+tok
   elif tok=='--':child='UNKNOWN_STEP_'+str(pos)
   else:child=tok
   if not optional:conjunction.append(child)
  alternatives.append(gate('AND',conjunction));return gate('OR',alternatives)
 tree=expression();assert pos==len(tokens);return tree

def leaves(tree):
 if isinstance(tree,str):return [tree] if tree not in ['TRUE','FALSE'] else []
 return [i for c in tree[1:] for i in leaves(c)]
def evaluate(tree,chosen):
 if isinstance(tree,str):return tree=='TRUE' or tree in chosen
 f=all if tree[0]=='AND' else any;return f(evaluate(c,chosen) for c in tree[1:])
def invert(tree):
 if isinstance(tree,str):return {'TRUE':'FALSE','FALSE':'TRUE'}.get(tree,tree)
 return gate('OR' if tree[0]=='AND' else 'AND',[invert(c) for c in tree[1:]])

def recurse(tree,p,upper):
 if isinstance(tree,str):return 1. if tree=='TRUE' else 0. if tree=='FALSE' else p.get(tree,1. if upper else 0.)
 vals=[recurse(c,p,upper) for c in tree[1:]]
 if tree[0]=='AND':return min(vals) if upper else max(0.,sum(vals)-len(vals)+1)
 return min(1.,sum(vals)) if upper else max(vals)

# Minimal true sets. To avoid exponential work, cap Cartesian product and record fallback.
def terms(t,cap=40000):
 if isinstance(t,str):return [frozenset()] if t=='TRUE' else [] if t=='FALSE' else [frozenset([t])]
 children=[terms(c,cap) for c in t[1:]]
 if t[0]=='OR': sets=set(itertools.chain.from_iterable(children))
 else:
  sets={frozenset()}
  for child in children:
   if len(sets)*len(child)>cap*2:raise TooLarge()
   sets={a|b for a in sets for b in child}
   if len(sets)>cap:raise TooLarge()
 # Remove supersets only when cheap; redundant certificates are harmless in LP.
 if len(sets)<=1000:
  small=[]
  for s in sorted(sets,key=lambda z:(len(z),sorted(z))):
   if not any(a<=s for a in small):small.append(s)
  sets=small
 if len(sets)>cap:raise TooLarge()
 return sorted(sets,key=lambda s:(len(s),sorted(s)))

def packing(paths,p):
 if not paths:return 0.,'empty'
 if any(not s for s in paths):return 1.,'constant'
 atoms=sorted(set.union(*(set(s) for s in paths)));idx={a:i for i,a in enumerate(atoms)};rr=[];cc=[]
 for j,s in enumerate(paths):
  for a in s:rr.append(idx[a]);cc.append(j)
  rr.append(len(atoms));cc.append(j)
 A=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(atoms)+1,len(paths))).tocsc(); b=np.array([p.get(a,1.) for a in atoms]+[1.]);res=linprog(-np.ones(len(paths)),A_ub=A,b_ub=b,bounds=(0,None),method='highs');assert res.success
 dual=-res.ineqlin.marginals;err=max(float(np.max(A@res.x-b)),float(np.max(1-A.T@dual)),abs(-res.fun-b@dual));assert err<1e-7
 certificate=';'.join(f'{a}:{v:.10g}' for a,v in zip(atoms+['TOTAL'],dual) if v>1e-9)
 return min(1.,max(0.,-res.fun)),certificate

def bounds(tree,p):
 ids=leaves(tree)
 if len(ids)==len(set(ids)):
  return recurse(tree,p,False),recurse(tree,p,True),'sharp_read_once','recursive Frechet','recursive Frechet'
 # Factor event into subcircuits with disjoint atom sets. Internal distributions may be coupled
 # arbitrarily at the event level; Frechet combination is therefore sharp if subbounds are sharp.
 if not isinstance(tree,str):
  groups=[]
  for child in tree[1:]:
   atoms=set(leaves(child)); hits=[j for j,(_,a) in enumerate(groups) if atoms&a]
   merged=[child]; union=set(atoms)
   for j in reversed(hits):
    cs,aa=groups.pop(j);merged.extend(cs);union|=aa
   groups.append((merged,union))
  if len(groups)>1:
   r=[bounds(gate(tree[0],cs),p) for cs,_ in groups];lo=[z[0] for z in r];hi=[z[1] for z in r]
   meth='sharp_disjoint_factorization' if all(z[2].startswith('sharp') for z in r) else 'conservative_factorization'
   return (max(0,sum(lo)-len(lo)+1),min(hi),meth,'factored:'+str([z[2] for z in r]),'factored:'+str([z[2] for z in r])) if tree[0]=='AND' else (max(lo),min(1,sum(hi)),meth,'factored:'+str([z[2] for z in r]),'factored:'+str([z[2] for z in r]))
 try:
  paths=terms(tree);hi,du=packing(paths,p)
 except TooLarge:
  hi,du=recurse(tree,p,True),'certificate cap exceeded'
 # If mandatory conjunction can have zero joint probability, the event has sharp lower zero.
 atoms=set(ids);mandatory=[a for a in atoms if not evaluate(tree,atoms-{a})]
 if mandatory and sum(p.get(a,0.) for a in mandatory)<=len(mandatory)-1:
  lo,dl=0.,'mandatory conjunction can be empty: '+','.join(sorted(mandatory))
 else:
  try:
   cuts=terms(invert(tree));complement,dl=packing(cuts,{k:1-v for k,v in p.items()});lo=max(0,1-complement)
  except TooLarge:
   lo,dl=recurse(tree,p,False),'certificate cap exceeded'
 method='conservative_recursive' if 'cap exceeded' in (dl,du) else 'sharp_packing'
 return lo,hi,method,dl,du

def min_missing(tree,present):
 try:return min(len(s-present) for s in terms(tree))
 except (TooLarge,ValueError):return None

def best_fraction(tree,present):
 try:
  paths=terms(tree);return max(len(s&present)/len(s) if s else 1 for s in paths)
 except (TooLarge,ValueError):return None

def minimum_cost_true(tree,weights):
 """Exact minimum weighted number of leaves in a true assignment via binary linear gates."""
 from scipy.optimize import milp,LinearConstraint,Bounds
 ids=sorted(set(leaves(tree)));index={a:i for i,a in enumerate(ids)};nodes=list(ids);lower=[];upper=[];constraints=[]
 def gate_index(t):
  if t in index:return index[t]
  child=[gate_index(c) for c in t[1:]];j=len(nodes);nodes.append(t);index[t]=j
  for i in child:
   constraints.append({j:1,i:-1});lower.append(-np.inf if t[0]=='AND' else 0);upper.append(0 if t[0]=='AND' else np.inf)
  r={j:1};r.update({i:-1 for i in child});constraints.append(r);lower.append(1-len(child) if t[0]=='AND' else -np.inf);upper.append(np.inf if t[0]=='AND' else 0)
  return j
 root=gate_index(tree);constraints.append({root:1});lower.append(1);upper.append(1);rr=[];cc=[];vv=[]
 for i,row in enumerate(constraints):
  for j,v in row.items():rr.append(i);cc.append(j);vv.append(v)
 A=coo_matrix((vv,(rr,cc)),shape=(len(constraints),len(nodes))).tocsc();c=np.array([weights.get(a,0) if isinstance(a,str) else 0 for a in nodes],float);r=milp(c,integrality=np.ones(len(nodes)),bounds=Bounds(0,1),constraints=LinearConstraint(A,lower,upper),options={'time_limit':10});assert r.success;chosen={a for a in ids if r.x[index[a]]>.5};assert evaluate(tree,chosen);return int(round(r.fun))
