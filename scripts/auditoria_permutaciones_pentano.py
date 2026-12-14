from pathlib import Path
import csv,itertools,collections
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'validation'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
def read(n):
 with (P/n).open() as f:return list(csv.DictReader(f))
E=collections.defaultdict(list)
for r in read('SI_40_extremos_y_barreras.csv'): E[r['silla']].append(r['minimo'])
V=[r['minimo'] for r in read('SI_minimos_referencia.csv')]
energy={r['silla']:float(r['E_hartree']) for r in read('SI_sillas_verificadas.csv')}
assert len(V)==11 and len(E)==20 and all(len(v)==2 for v in E.values())
B=[tuple(f'S{i:02}' for i in range(a,a+4)) for a in (7,11)]
pre=sorted(set(E)-set(B[0])-set(B[1]),key=energy.get)
low=[s for s in pre if energy[s]<min(map(energy.get,B[0]))]; high=[s for s in pre if s not in low]
def run(order):
 p={v:v for v in V}; c=len(V); b=0; out={}
 def root(v):
  while p[v]!=v:v=p[v]
  return v
 for s in order:
  a,z=map(root,E[s]); before=(c,b)
  if a!=z:p[a]=z;c-=1;t='merge'
  else:b+=1;t='cycle'
  out[s]=(t,*before,c,b)
 return out
rows=[]; counts=collections.Counter(); patterns=[collections.Counter(),collections.Counter()]
for i,a in enumerate(itertools.permutations(B[0]),1):
 for j,b in enumerate(itertools.permutations(B[1]),1):
  o=run(low+list(a)+list(b)+high)
  for k,seq in enumerate((a,b)):
   types=[o[s][0] for s in seq]; counts[k,types.count('merge'),types.count('cycle')]+=1
   if (k==0 and j==1) or (k==1 and i==1):
    patterns[k][tuple(sorted(s for s in seq if o[s][0]=='merge'))]+=1
    for step,s in enumerate(seq,1):rows.append([k+1,i if k==0 else j,' '.join(seq),step,s,*o[s]])
  assert o[high[-1]][-2:]==(1,10)
with (OUT/'SI_permutaciones_bloques.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['block','permutation','order','step','saddle','event','beta0_before','beta1_before','beta0_after','beta1_after']);w.writerows(rows)
print('counts',counts,'patterns',patterns,'low',low,'high',high)
for block in B:
 print('spread', (max(map(energy.get,block))-min(map(energy.get,block)))*627.509474)
 print([(s,E[s]) for s in block])
print(run(low+list(B[0])+list(B[1])+high))