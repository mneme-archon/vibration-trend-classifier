import os,json,math,bisect
from pathlib import Path
from statistics import median as M

def f(t,y,e=True):
 n=len(t)
 if n<15 or t[-1]-t[0]<14:return 'insufficient_data',None
 d=[y[i]-y[i-1] for i in range(1,n)];m=M(d);s=max(.015,M([abs(v-m) for v in d])*1.048)
 z=[];u=[]
 for i,v in enumerate(y):
  q=y[max(0,i-2):i]+y[i+1:i+3]
  if abs(v-M(q))<max(.65,6*s):u.append(t[i]);z.append(v)
 N=len(z)
 if N<8:return 'no_change',None
 if e:
  for k in range(2,6):
   j=N-k;B=M(z[max(0,j-12):j]);h=M(z[j:])-B
   p=bisect.bisect_left(t,u[j]);o=(t[p-1]+t[p])/2
   O=any(min(z[i:i+3])>B+.6*h for i in range(max(0,j-12)))
   if z[j-1]<B+.25*h and h>max(.2,4*s) and min(z[j:])>B+.5*h and t[-1]-o<7 and not O and t[p]-t[p-1]<7:
    r=f(t[:p],y[:p],False)
    return r if r[1]!=None else ('insufficient_data',None)
 h=max(1,(N+279)//280);x=[M(u[i:i+h]) for i in range(0,N,h)];v=[M(z[i:i+h]) for i in range(0,N,h)];L=len(v)
 P=[[0.] for _ in range(4)]
 for a,b in zip(x,v):
  for p,c in zip(P,(a,a*a,b,a*b)):p.append(p[-1]+c)
 T,Q,Y,R=P;S=Y[-1];V=sum(b*b for b in v)-S*S/L
 H=(0,)*6
 for a in range(3,L-3):
  for b in range(a,L):
   c=x[b]-x[a] or 1;j=b-a
   A=(T[b]-T[a]-j*x[a])/c+L-b
   C=(Q[b]-Q[a]-2*x[a]*(T[b]-T[a])+j*x[a]**2)/c**2+L-b
   E=(R[b]-R[a]-x[a]*(Y[b]-Y[a]))/c+S-Y[b]
   d=C-A*A/L
   D=(E-A*S/L)/d;B=(S-D*A)/L;G=D*D*d
   if D>max(.16,3*s) and G>H[0]:H=(G,0,a,b,B,D)
   if b>a+1 and L-b>=3:
    l=Y[a]/a;r=(Y[b]-Y[a])/(b-a);e=(S-Y[b])/(L-b)
    G=Y[a]**2/a+(Y[b]-Y[a])**2/(b-a)+(S-Y[b])**2/(L-b)-S*S/L-3*s*s
    if r-l>max(.2,3*s) and e-l<.65*(r-l) and G>H[0]:H=(G,1,a,b,l,r-l)
 G,K,a,b,B,D=H
 if G<max(.35*V,8*s*s):return 'no_change',None
 J=bisect.bisect_left(u,x[a])
 if K or b-a<3:
  o=(u[J-1]+u[J])/2
 else:
  B=M(z[:max(6,J//2)])
  j=next((i for i in range(1,N-2) if M(z[i:i+3])>B+.15*D),J)
  o=(u[j-1]+u[j])/2 if D>1.9 else x[a]-1.5*(z[J]>B+s)
 p=bisect.bisect_left(t,o)
 if p<6 or t[p-1]-t[0]<10 or n-p<7 or t[-1]-t[p]<14:return 'no_change',None
 if any(u[i+6]-u[i]>=5 and min(z[i:i+7])>B+.65*D for i in range(max(0,J-7))):return 'no_change',None
 if K:
  if t[p]-t[p-1]>7:return 'no_change',None
  return 'spike_recovery',o
 r=b>=L-4 or M(v[-max(4,L//10):])-M(v[-max(10,L//4):-max(4,L//10)])>max(.09,2*s)
 return ('sustained_rise' if r else 'step_stable'),o

p=next(Path(os.getenv('MAKEFUN_INPUT_DIR','/input')).glob('*.in'));d=json.loads(p.read_text());t=d['timestamps'];y=list(map(math.log,d['values']));v=sorted(y);k=max(range(len(v)-1),key=lambda i:v[i+1]-v[i])
if v[k+1]-v[k]>.4 and v[k]<-1.6 and len(v)-k-1>=max(6,len(v)*.1):
 c=(v[k]+v[k+1])/2;t,y=map(list,zip(*[(a,b) for a,b in zip(t,y) if b>c]))
l,o=f(t,y);q=Path(os.getenv('MAKEFUN_OUTPUT_DIR','/output'));q.mkdir(parents=True,exist_ok=True);(q/(p.stem+'.out')).write_text(json.dumps({'label':l,'onset_time':o})+'\n')
