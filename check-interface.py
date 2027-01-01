# Public WMF2 finite audit. Python 3 standard library; no network or data files.
# Exact rational arithmetic in all assertions. y=2; V=n(t) mod 3. No asymptotic test.
from fractions import Fraction as F
from math import comb,isqrt
def factors(n):
 a=[];d=2
 while d*d<=n:
  while n%d==0:a.append(d);n//=d
  d+=1
 if n>1:a.append(n)
 return a
def mean(vals):
 vals=list(vals);return sum(vals,F(0))/len(vals)
def h(m,r,k):
 return F(comb(r-k,m),comb(r,m)) if r-k>=m else F(0)
def zpow(a,k):return a**max(0,k)
def audit(M):
 H=2**M;X=4*H; ns=[2*H+2*x+1 for x in range(H)]; fs=[factors(n) for n in ns]
 P={x for x,f in enumerate(fs) if len(f)==1};R={x for x,f in enumerate(fs) if f[0]**4>X}
 m=len(P);r=len(R);a=F(m,r);b=1-a; rows=[tuple(t-2**i for i in range(M) if t>=2**i) for t in range(H)]
 KP=[sum(x in P for x in row) for row in rows];KR=[sum(x in R for x in row) for row in rows]
 de=mean((int(k==0)-h(m,r,j) for k,j in zip(KP,KR)));db=mean((int(k==0)-b**j for k,j in zip(KP,KR)))
 exact=bern=flow=loo=C=S=N=TT=ES=F(0);classes=[[t for t in range(H) if ns[t]%3==v] for v in range(3)]
 ps=sorted({fs[x][0] for x in R-P})
 for p in ps:
  Rp={x for x in R if fs[x][0]>=p};Ap={x for x in R if fs[x][0]==p};R0=Rp-Ap
  B={x for x in range(H) if ns[x]%p==0 and min(factors(ns[x]//p))>2}
  assert B&Rp==Ap
  ap=F(m,len(Rp));bp=1-ap;cp=F(len(Ap),len(Rp));b0=1-F(m,len(R0));lam=F(len(Ap),len(B));K=[sum(x in Rp for x in row) for row in rows];d=[sum(x in Ap for x in row) for row in rows];L=[lam*sum(x in B for x in row) for row in rows];G=[zpow(bp,k-1) for k in K]
  exact+=mean(h(m,len(R0),k-j)-h(m,len(Rp),k) for k,j in zip(K,d))
  bern+=mean(b0**(k-j)-bp**k for k,j in zip(K,d))
  flow+=ap*mean((j-cp*k)*g for k,j,g in zip(K,d,G))
  loo+=ap*mean(sum((int(x in Ap)-cp*int(x in Rp))*zpow(bp,k-int(x in Rp)) for x in row) for k,row in zip(K,rows))
  C+=ap*mean((j-l)*g for j,l,g in zip(d,L,G))
  TT+=ap*mean(sum((int(x in Ap)-lam*int(x in B))*zpow(bp,k-int(x in Rp)) for x in row) for k,row in zip(K,rows))
  N+=ap*ap*mean((l-lam*j)*g*int(k>=1) for l,j,g,k in zip(L,d,G,K))
  for tv in classes:
   rho=mean(K[t] for t in tv);eg=mean(G[t] for t in tv)
   SS=-ap*cp*(mean(K[t]*G[t] for t in tv)-rho*eg)
   assert SS>=0
   S+=F(len(tv),H)*SS
   ES+=F(len(tv),H)*ap*(mean(L[t]*G[t] for t in tv)-cp*rho*eg)
   # conditional Palm identity, extend illegal slots by zero
   left=rho*mean(bp**K[t] for t in tv)-mean(K[t]*G[t] for t in tv)
   right=F(0)
   for i in range(M):
    rr=[int(t>=2**i and t-2**i in Rp) for t in tv]
    ww=[zpow(bp,K[t]-rr[j]) for j,t in enumerate(tv)]
    pi=mean(rr);ew=mean(ww);erw=mean(v*w for v,w in zip(rr,ww))
    right-=erw-pi*ew+ap*pi*erw
   assert left==right
 assert exact==de and bern==db and flow==loo and flow==C+S+ES and C==TT-N
 B0=R-P;S0={x for x in R if len(fs[x])==2};T0={x for x in R if len(fs[x])==3}
 assert P|S0|T0==R
 delta2=mean(comb(k,2)-a*a*comb(j,2) for k,j in zip(KP,KR))
 kp=mean(F(k,2)*((1-a)*(k-1)-a*(j-k)) for k,j in zip(KP,KR))
 jb=mean(a*F(j-k,2)*((1-a)*k-a*(j-k-1)) for k,j in zip(KP,KR))
 assert delta2==(1+a)*kp+jb
 print(f'M={M:2d} H={H:4d} m={m:3d} r={r:3d} D_exact={float(de):+.10f} flow={float(flow):+.10f} shadow_error={float(ES):+.10f}')
if __name__=='__main__':
 for M in (4,6,8,10):audit(M)
 print('PASS: exact finite identities only; no asymptotic or WMF2 claim.')
