import os,json
from math import *
from statistics import *
from itertools import *
from pathlib import Path
from bisect import bisect_left as F
M=median
p=next(Path(os.getenv('MAKEFUN_INPUT_DIR','/input')).glob('*.in'));d=json.loads(p.read_text());t=d['timestamps'];y=list(map(log,d['values']))
z=sorted(y);g=max(range(len(z)-1),key=lambda i:z[i+1]-z[i]);c=(z[g]+z[g+1])/2 if (z[g+1]-z[g]>1.75 or .4<z[g+1]-z[g]<1 and g<len(z)/2) and len(z)-g-1>=max(6,len(z)*.08) else -1e99
t,y=map(list,zip(*[(a,b) for a,b in zip(t,y) if b>c]));n=len(t)
def f(t,y,u=1):
 n=len(t);e=max(.012,M([abs(y[i]-y[i-1]) for i in range(1,n)])/.954)
 q=[i for i in range(n) if i==0 or i==n-1 or abs(y[i]-M(y[max(0,i-2):i]+y[i+1:i+3]))<max(.65,6*e)]
 T=[t[i] for i in q];Y=[y[i] for i in q];h=len(T)
 if u:
  for k in range(2,6):
   if h>k+6:
    j=q[-k];b=M(Y[:-k]);v=M(Y[-k:]);r=(t[j-1]+t[j])/2
    if y[j-1]<b+max(.15,3*e)<min(Y[-k:]) and v-b>max(.2,4*e) and t[-1]-r<7 and t[j]-t[j-1]<7 and not any(min(Y[i:i+3])>v-.2 for i in range(h-k-2)):
     l,o=f(t[:j],y[:j],0)
     return l or 1,o
 w=(h+279)//280;X,Z=[[M(v[i:i+w]) for i in range(0,h,w)] for v in (T,Y)];m=len(X)
 def P(a):return [0,*accumulate(a)]
 S=P(Z);V=P(X);W=P([x*x for x in X]);U=P([x*z for x,z in zip(X,Z)]);s=S[-1];c=s*s/m;E=e*e;v=max(.25*(sum(z*z for z in Z)-c),8*E);r=None
 for a in range(3,m-3):
  for b in range(a,m):
   d=X[b]-X[a] or 1;k=b-a;x=(V[b]-V[a]-k*X[a])/d+m-b;z=(W[b]-W[a]-2*X[a]*(V[b]-V[a])+k*X[a]**2)/d**2+m-b;y=(U[b]-U[a]-X[a]*(S[b]-S[a]))/d+s-S[b]
   for P,x,z,y in ((0,x,z,y),(1,b-a,b-a,S[b]-S[a])):
    k=z-x*x/m
    if k>1e-9:
     D=(y-x*s/m)/k;B=(s-D*x)/m;g=D*D*k-2*(1+P)*E
     if D>.18 and g>v and (not P or b<m-3 and (s-S[b])/(m-b)<B+.55*D):v=g;r=a,b,B,D,P
 if not r:return 0,None
 a,b,B,D,P=r
 A=X[a];C=X[b]
 if P or C-A<14 or any(T[i]-T[i-1]>7 for i in range(1,h) if A<=T[i]<=C):
  j=next((i for i in range(h-2) if T[i]>=A-4 and M(Y[i:i+3])>B+(.65 if D<.3 else .35)*D),0)
 else:
  k=F(T,A);v=B+2*sqrt(max(0,pvariance(Y[:k])-E));r=next((i for i in range(k,h-2) if M(Y[i:i+3])>v+2*e),k);j=F(T,T[r]-3)
 o=(T[max(0,j-1)]+T[j])/2;k=F(t,o)
 if k<6 or t[k-1]-t[0]<10 or n-k<7 or t[-1]-t[k]<14 or any(max(abs(v-B-D) for v in Y[i:i+3])<.3*D for i in range(max(0,j-3))) or P and T[j]-T[max(0,j-1)]>7:return 0,None
 return (2 if P else 3 if b==m-1 or M(Z[-max(3,m//10):])-M(Z[-max(6,m//4):-max(3,m//10)])>max(.12,2*e) else 4),o
l,o=(1,None) if n<15 or t[-1]-t[0]<14 else f(t,y)
f=Path(os.getenv('MAKEFUN_OUTPUT_DIR','/output'));f.mkdir(parents=True,exist_ok=True);(f/(p.stem+'.out')).write_text(json.dumps({'label':['no_change','insufficient_data','spike_recovery','sustained_rise','step_stable'][l],'onset_time':o})+'\n')
