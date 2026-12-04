import os,json,math
p=os.getenv('MAKEFUN_INPUT_DIR','/input');f=next(a for a in os.listdir(p) if a.endswith('.in'));a=json.load(open(p+'/'+f));t=a['timestamps'];v=list(map(math.log,a['values']));s=sorted(v);n=len(s);g,k=max((s[i]-s[i-1],i) for i in range(1,n));b=(s[k]+s[k-1])/2 if n-k>=max(4,n/10) and (g>1.5 or .4<g<.8 and s[k-1]-s[0]<.8<s[-1]-s[k]) else -1e9
t=[a for a,c in zip(t,v) if c>b];v=[c for c in v if c>b];n=len(t);l='insufficient_data';o=None
if n>=15 and t[-1]-t[0]>=14:
 l='no_change';u=[sorted(v[max(0,i-1):i+2])[1] for i in range(n)];h=max(.015,1.55*sorted(abs(a-b) for a,b in zip(u,u[1:]))[(n-1)//2]);q=0
 for A in range(2):
  N=len(u);b=sorted(u[-max(12,N//4):-5]);b=b[len(b)//2];j=N
  while j and u[j-1]>b+max(.18,4*h):j-=1
  if not A and 2<=N-j<=5 and j>5 and t[-1]-(t[j-1]+t[j])/2<7 and u[-1]>u[j]-.2 and max(u[:j-1])<u[-1]-.1:q=1;u=u[:j];continue
  w=(N+89)//90;c=[sorted(a:=u[i:i+w])[len(a)//2] for i in range(0,N,w)];m=len(c);s=[0]
  for a in c:s.append(s[-1]+a)
  d,k=max(((s[-1]-s[k])/(m-k)-s[k]/k,k) for k in range(2,m-1));b=s[k]/k;e=sum(c[-3:])/3;z=max(c[k:]);R=any(max(abs(a-e) for a in v[i:i+5])<max(.1,3*h) for i in range(k*w-4));j=k*w
  if d>max(.12,3*h) and (not R or z-e>.45*(z-b)):
   b=sorted(u[:max(6,j//2)]);b=b[len(b)//2];s=sorted(abs(a-b) for a in u[:max(6,j//2)]);H=max(4*h,4*s[len(s)//2]);j=next((i for i in range(6,N-2) if t[i-1]-t[0]>=10 and min(u[i:i+3])>b+H),j)
   if j>=6 and t[j-1]-t[0]>=10 and n-j>=7 and t[-1]-t[j]>=14:
    p=c[max(j//w,m-max(8,m//5)):max(j//w+1,m-max(5,m//10))];l='spike_recovery' if z-e>.45*(z-b) and e-b<.55*(z-b) else 'sustained_rise' if e-sum(p)/len(p)>max(2*h,.1*(z-b)) else 'step_stable'
    if not(l=='spike_recovery' and t[j]-t[j-1]>20):o=max(t[0],(t[j-1]+t[j])/2-3-(l=='sustained_rise'))
    else:l='no_change'
  if o is None and q:l='insufficient_data'
  break
p=os.getenv('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(p,exist_ok=True);open(p+'/'+f[:-3]+'.out','w').write(json.dumps(dict(label=l,onset_time=o))+'\n')
