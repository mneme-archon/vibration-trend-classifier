import os,json;from math import*;from itertools import accumulate as A;from glob import glob;from statistics import median as M;a=lambda a,c,b:len(a)>=c and a[-1]-a[0]>=b
def g(X,ac):
 B=list(map(log,ac));t=sorted(B);Z,c=max(((t[a]-t[a-1],a)for a in range(1,len(t))));U=(t[c]+t[c-1])/2 if Z>1.2 and t[c-1]<log(0.2)else-1e+99;z=[a for a,b in enumerate(B)if b>U];i,u=([a[b]for b in z]for a in(X,B))
 if not a(i,15,14):return(1,None)
 m=max(0.012,1.048*M((abs(a-b)for a,b in zip(u,u[1:]))));D=max(0.15,2.5*m);P=max(5,4*M((b-a for a,b in zip(i,i[1:]))));p=[b for a,b in enumerate(z)if abs(u[a]-M(u[max(0,a-2):a]+u[a+1:a+3]))<=max(1.5,6*m)];f,g=([a[b]for b in p]for a in(X,B));C=0
 for ab in range(2,6):
  c=len(g)-ab;o=z.index(p[c])
  if min(g[c:])>max(g[:c])+D and i[-1]-(i[o-1]+i[o])/2<7 and(f[c]-f[c-1]<=P)and(p[c]-p[c-1]==o-z.index(p[c-1])):f=f[:c];g=g[:c];i=i[:o];C=1;break
 if len(g)<8:return(C,None)
 R=(len(g)+299)//300;k,T=([M(a[b:b+R])for b in range(0,len(a),R)]for a in(f,g));l=len(k);N,I,n,J=[[0]+list(A(a))for a in zip(*[(a,a*a,b,a*b)for a,b in zip(k,T)])];y=n[-1];v=(0,0,0,0,0,0)
 for d in range(1,l-2):
  e=(k[d-1]+k[d])/2;h=n[d]/d
  if e-k[0]<9:continue
  for b in range(d,l):
   S=l-b;E=k[b]-e;L=b-d;K=N[b]-N[d];V=(K-e*L)/E+S;H=(I[b]-I[d]-2*e*K+e*e*L)/E**2+S;W=(J[b]-J[d]-e*(n[b]-n[d]))/E+y-n[b];j=(W-h*V)/H;q=j*j*H-l*(h-y/l)**2-2*m*m*(b>d)
   if j>=D and q>v[0]:v=(q,h,j,e,k[b],2+(k[-1]-k[b]>=7 and M(g[-4:])<h+j+max(0.06,m)))
   if d+1<b<l-2 and k[b-1]-k[d]>=1.5:
    s=(n[b]-n[d])/(b-d);w=(y-n[b])/(l-b);j=s-h;q=d*h*h+(b-d)*s*s+(l-b)*w*w-y**2/l-3*m*m
    if j>=D and s-w>=max(D,0.45*j)and(q>v[0]):v=(q,h,j,e,k[b],4)
 q,h,j,e,w,G=v
 if q<max(0.3*(sum((a*a for a in T))-y**2/l),5*m*m):return(C,None)
 if G==2:
  O=exp(h);Y=exp(M(g[-5:]))-O;F=lambda a:next(((f[b-1]+f[b])/2 for b in range(1,len(f)-2)if M(g[b:b+3])>log(O+a*Y)),f[-1]);x,r=(F(0.1),F(0.8));e=x-(r-x)/7;Q=x-0.547*(r-x);s=F(0.4)
  if abs(Q-s+2.414*(r-s))<0.15*(r-x):e=Q
 o=sum((a<e for a in i));c=sum((a<e for a in f));r=[a for a,b in zip(f,g)if a<e-2 and b>h+0.65*j];aa=[a for a,b in zip(f,g)if a>w+2 and b>h+0.65*j]
 if a(i,15,14)and a(i[:o],6,10)and a(i[o:],7,14)and(not(a(r,4,7)and len(r)>0.18*o))and(not(G==4 and(a(aa,4,7)or f[c]-f[c-1]>P or p[c]-p[c-1]>1))):return(G,e)
 return(C,None)
c=glob(os.getenv('MAKEFUN_INPUT_DIR','/input')+'/*.in')[0];b=json.load(open(c));e,f=g(*map(b.get,sorted(b)));d=os.getenv('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(d,exist_ok=True);open(d+'/'+c.split('/')[-1][:-3]+'.out','w').write(json.dumps(dict(label='no_change insufficient_data sustained_rise step_stable spike_recovery'.split()[e],onset_time=f))+'\n')
