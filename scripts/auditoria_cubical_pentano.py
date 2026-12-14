from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
import pandas as pd,numpy as np
p=ROOT / 'data/Pentano_Energy_Relativa.txt'; x=pd.read_csv(p,sep='\t',header=None,names=['a','b','e']); x.a%=360;x.b%=360
s=pd.read_csv(ROOT / 'validation/SI_sillas_verificadas.csv'); out=[]
for mode in ['mean','first','last']:
 E=x.groupby(['a','b']).e.agg(mode).unstack().values;n,m=E.shape; cells={}
 for i in range(n):
  for j in range(m):
   a=(i,j);b=((i+1)%n,j);c=(i,(j+1)%m);d=(b[0],c[1]); v=lambda z:(0,*z); h=(1,i,j,0); k=(1,i,j,1)
   cells[v(a)]=(E[a],[]);cells[h]=(max(E[a],E[b]),[v(a),v(b)]);cells[k]=(max(E[a],E[c]),[v(a),v(c)]);cells[(2,i,j)]=(max(E[a],E[b],E[c],E[d]),[h,k,(1,*b,1),(1,*c,0)])
 order=sorted(cells,key=lambda z:(cells[z][0],z)); ix={z:i for i,z in enumerate(order)}; red={}; births=set(); pairs=[]
 for j,z in enumerate(order):
  col=set(ix[t] for t in cells[z][1]);
  while col and max(col) in red: col^=red[max(col)]
  if col:
   i=max(col);red[i]=col;births.remove(i);pairs.append((order[i],z,cells[order[i]][0],cells[z][0]))
  else: births.add(j)
 pairs += [(order[i],None,cells[order[i]][0],np.inf) for i in births]; pairs=[r for r in pairs if r[3]>r[2]]
 print(mode,[(d,sum(r[0][0]==d for r in pairs),sum(r[0][0]==d and np.isinf(r[3]) for r in pairs)) for d in range(3)])
 events=[]
 for b,d,eb,ed in pairs:
  z=d if b[0]==0 else b if b[0]==1 else None
  if z is None:continue
  v=max(cells[z][1],key=lambda t:cells[t][0]); events.append((v[1]*10,v[2]*10,cells[z][0], 'H0_merge' if b[0]==0 else 'H1_essential' if np.isinf(ed) else 'H1_finite'))
 used=[];dist=[]
 for r in s.itertuples():
  ds=[np.hypot(*((np.array(e[:2])-np.array([r.phi,r.psi])+180)%360-180)) for e in events]; j=int(np.argmin(ds));used.append(j);dist.append(ds[j]);out.append([mode,r.silla,*events[j],ds[j]])
 print('match',len(set(used)),max(dist),'essential',[(r[2],r[0][0]) for r in pairs if np.isinf(r[3])])
pd.DataFrame(out,columns=['boundary','silla','phi_event','psi_event','energy','event','distance_deg']).to_csv(OUT / 'SI_correspondencia_topologica.csv',index=False)