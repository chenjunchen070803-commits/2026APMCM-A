"""Two-stage cumulative-service LP; no current realized demand enters dispatch."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
COST=None
def lp(I,S,U,queued,budget,d,repl,cap,priority,served,cum,lead,ship,*,risk=.35,gamma=.60,fairmode='adaptive',fairpen=3.,alpha=.8):
 K,H,J=d.shape;M=len(I);pi=np.array([.25,.5,.25]) if K==3 else np.ones(K)/K; nX=H*M*J;nZ=K*H*J;ig=nX+nZ;iv=ig+K*J;ixi=iv+1;iff=ixi+K;n=iff+1
 X=np.arange(nX).reshape(H,M,J);Z=np.arange(nX,ig).reshape(K,H,J);G=np.arange(ig,iv).reshape(K,J);co=np.arange(H,0,-1)[:,None]*priority[None,:];C=np.zeros(n);C[X.ravel()]=.002*np.tile(COST.ravel(),H);C[iv]=risk;C[ixi:ixi+K]=risk*pi/(1-alpha);D=U[None,None,:]+np.cumsum(d,axis=1);Dtot=cum[None,:]+d.sum(axis=1);L0=(D*priority).sum((1,2));
 for k in range(K):
  C[Z[k].ravel()]=-(1-risk)*pi[k]*co.ravel()
  if fairmode=='soft':C[G[k]]=fairpen*pi[k]*max(Dtot[k].sum()/J,1)/np.maximum(Dtot[k],1)
 rr=[];cc=[];vv=[];rhs=[]
 def add(ids,vals,b):
  rr.extend([len(rhs)]*len(ids));cc.extend(ids);vv.extend(vals);rhs.append(float(b))
 add(X.ravel(),np.tile(COST.ravel(),H),budget)
 for h in range(H):
  for i in range(M):
   ids=X[:h+1,i].ravel();add(ids,np.ones(len(ids)),I[i]+repl[:h+1,i].sum());add(X[h,i],np.ones(J),ship[i])
 for k in range(K):
  for j in range(J):
   for h in range(H):
    ids=Z[k,:h+1,j];add(ids,np.ones(h+1),D[k,h,j]);a=[]
    for i in range(M):
     end=h-int(lead[i,j])+1
     if end>0:a.extend(X[:end,i,j])
    add(np.r_[ids,a].astype(int),np.r_[np.ones(h+1),-np.ones(len(a))],S[j]+queued[:h+1,j].sum())
   if fairmode=='adaptive':add(np.r_[Z[k,:,j],iff],np.r_[-np.ones(H),Dtot[k,j]],served[j])
   elif fairmode=='soft':add(np.r_[Z[k,:,j],G[k,j]],-np.ones(H+1),served[j]-gamma*Dtot[k,j])
  add(np.r_[Z[k].ravel(),iv,ixi+k],np.r_[-co.ravel(),-1,-1],-L0[k])
 bounds=[(0,float(a)) for a in cap.ravel()]+[(0,None)]*(n-nX);bounds[iff]=(0,gamma if fairmode=='adaptive' else 0)
 # Issuance happens after current demand is revealed; each scenario can issue greedily.
 for k in range(K):
  now=np.minimum(U+d[k,0],S+queued[0]);
  for j in range(J):bounds[Z[k,0,j]]=(now[j],now[j])
 for h in range(H):
  for i in range(M):
   for j in range(J):
    if h+lead[i,j]>=H:bounds[X[h,i,j]]=(0,0)
 A=coo_matrix((vv,(rr,cc)),shape=(len(rhs),n)).tocsr();b=np.asarray(rhs);count=1;floor=0.
 if fairmode=='adaptive':
  c=np.zeros(n);c[iff]=-1;res=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs');assert res.success,res.message;floor=max(0.,min(gamma,res.x[iff])-1e-7);bounds[iff]=(floor,gamma);count+=1
 res=linprog(C,A_ub=A,b_ub=b,bounds=bounds,method='highs');assert res.success,res.message;viol=max(0.,float(np.max(A@res.x-b)),float(-res.x.min()));assert viol<1e-5,viol
 if fairmode=='adaptive':
  for k in range(K):assert np.all(served+res.x[Z[k]].sum(0)+1e-5>=floor*Dtot[k])
 return np.maximum(res.x[X],0),floor,count,viol
