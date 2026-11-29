"""Controlled CPU development experiment. Final test imagery is not read."""
import argparse,io,tarfile,time,json
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
import torch
from torch import nn
from torch.nn import functional as F
from scipy.ndimage import uniform_filter
import joblib
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/stage5/training';OUT.mkdir(exist_ok=True,parents=True)
class Block(nn.Module):
 def __init__(self,i,o):
  super().__init__();self.b=nn.Sequential(nn.Conv2d(i,o,3,padding=1),nn.GroupNorm(4,o),nn.ReLU(),nn.Conv2d(o,o,3,padding=1),nn.GroupNorm(4,o),nn.ReLU())
 def forward(self,x):return self.b(x)
class UNet(nn.Module):
 def __init__(self):
  super().__init__();self.e1=Block(4,8);self.e2=Block(8,16);self.b=Block(16,32);self.up2=nn.ConvTranspose2d(32,16,2,2);self.d2=Block(32,16);self.up1=nn.ConvTranspose2d(16,8,2,2);self.d1=Block(16,8);self.out=nn.Conv2d(8,1,1)
 def forward(self,x):
  a=self.e1(x);b=self.e2(F.max_pool2d(a,2));c=self.b(F.max_pool2d(b,2));d=self.d2(torch.cat([self.up2(c),b],1));return self.out(self.d1(torch.cat([self.up1(d),a],1)))
def area(z):
 a=6378137.;e=np.sqrt(1-(1-1/298.257223563)**2);u=np.sin(np.deg2rad(np.linspace(z.north,z.south,257)));f=u/(2*(1-e*e*u*u))+np.arctanh(e*u)/(2*e);return a*a*(1-e*e)*np.deg2rad((z.east-z.west)/256)*abs(np.diff(f))/1e6
def features(x):
 s=x[:,:,3];mu=uniform_filter(s,5);sd=np.sqrt(np.maximum(uniform_filter(s*s,5)-mu*mu,0));gm=uniform_filter(x[:,:,:3].mean(2),5);return np.dstack((x,mu,sd,gm))
def main():
 global OUT
 p=argparse.ArgumentParser();p.add_argument('--tar',required=True);p.add_argument('--model',choices=['normalized_unet','area_unet'],required=True);p.add_argument('--epochs',type=int,default=10);p.add_argument('--crop',type=int,default=64);p.add_argument('--threads',type=int,default=2);p.add_argument('--seed',type=int,default=20261126);p.add_argument('--area-weight',type=float,default=1.);p.add_argument('--out-dir',type=Path,default=OUT);a=p.parse_args();OUT=a.out_dir;OUT.mkdir(exist_ok=True,parents=True);t0=time.monotonic();torch.set_num_threads(a.threads);torch.set_num_interop_threads(1)
 m=pd.read_csv(ROOT/'results/stage1/spatial_split.csv');tr=m[m.split=='train'];cal=m[m.split=='calibration'];val=m[m.split=='validation'];assert (len(tr),len(cal),len(val))==(551,114,110)
 tar=tarfile.open(a.tar);members={x.name:x for x in tar.getmembers() if x.isfile()}
 def rd(path):return np.asarray(Image.open(io.BytesIO(tar.extractfile(members[path]).read())))
 def load(frame):
  xx=[];yy=[];vv=[];ww=[]
  for z in frame.itertuples():
   o=rd(z.optical_path);s=rd(z.sar_path);y=rd(z.label_path)==1;v=~(np.all(o==0,axis=2)&(s==255));xx.append(np.dstack((o[:,:,:3],s)));yy.append(y);vv.append(v);ww.append(area(z))
  return np.stack(xx),np.stack(yy),np.stack(vv),np.stack(ww)
 X,Y,V,W=load(tr);C=load(cal);D=load(val);tar.close();print('data loaded',time.monotonic()-t0,flush=True)
 q=X[:,::4,::4,:][V[:,::4,::4]]/255.;mean=q.mean(0).astype('float32');std=np.maximum(q.std(0),.03).astype('float32')
 B=8;crop=a.crop;hist=[];lam=a.area_weight if a.model=='area_unet' else 0.;torch.manual_seed(a.seed);rng=np.random.default_rng(a.seed);net=UNet().to(memory_format=torch.channels_last);opt=torch.optim.AdamW(net.parameters(),lr=.001,weight_decay=.0001)
 for ep in range(a.epochs):
  net.train();order=rng.permutation(len(X));losses=[];ls_area=[]
  for k in range(0,len(order),B):
   xx=[];yy=[];vv=[];ww=[]
   for i in order[k:k+B]:
    r,c=rng.integers(0,257-crop,size=2);x=X[i,r:r+crop,c:c+crop];y=Y[i,r:r+crop,c:c+crop];v=V[i,r:r+crop,c:c+crop];w=np.broadcast_to(W[i,r:r+crop,None],y.shape)
    rot=int(rng.integers(4));flip=bool(rng.integers(2));x,y,v,w=[np.rot90(z,rot,axes=(0,1)) for z in (x,y,v,w)]
    if flip:x,y,v,w=[np.flip(z,axis=1) for z in (x,y,v,w)]
    xx.append(x);yy.append(y);vv.append(v);ww.append(w)
   x=torch.from_numpy(((np.stack(xx).astype('float32')/255-mean)/std).transpose(0,3,1,2).copy());y=torch.from_numpy(np.stack(yy)[:,None].astype('float32'));v=torch.from_numpy(np.stack(vv)[:,None].astype('float32'));w=torch.from_numpy(np.stack(ww)[:,None].astype('float32'))*v
   z=net(x.contiguous(memory_format=torch.channels_last));q=z.sigmoid();bce=(F.binary_cross_entropy_with_logits(z,y,reduction='none')*v).sum()/v.sum().clamp_min(1);dice=1-(2*(q*y*v).sum()+1)/(((q+y)*v).sum()+1);ae=(((w*(q-y)).sum((1,2,3))/w.sum((1,2,3)).clamp_min(1e-8))**2).mean();loss=bce+dice+lam*ae
   opt.zero_grad();loss.backward();opt.step();losses.append(float(loss.detach()));ls_area.append(float(ae.detach()))
  rec=dict(model=a.model,epoch=ep+1,train_loss=np.mean(losses),train_area_loss=np.mean(ls_area),tiles=len(X));hist.append(rec);pd.DataFrame(hist).to_csv(OUT/f'{a.model}_history.csv',index=False);print(rec,flush=True)
  torch.save(dict(state_dict=net.state_dict(),mean=mean.tolist(),std=std.tolist(),area_lambda=lam,epochs=ep+1,seed=a.seed),OUT/f'{a.model}.pt')
 torch.save(dict(state_dict=net.state_dict(),mean=mean.tolist(),std=std.tolist(),area_lambda=lam,epochs=a.epochs,seed=a.seed),OUT/f'{a.model}.pt')
 def infer(data):
  x=data[0];out=[];net.eval()
  with torch.no_grad():
   for i in range(0,len(x),4):
    z=(x[i:i+4].astype('float32')/255-mean)/std;out.append(net(torch.from_numpy(z.transpose(0,3,1,2)).contiguous(memory_format=torch.channels_last)).sigmoid()[:,0].numpy())
  return np.concatenate(out)
 for frame,data,fn in [(cal,C,'calibration'),(val,D,'validation')]:
  prob=infer(data);np.save(OUT/f'{fn}_{a.model}.npy',prob)
  if False:
   rf=joblib.load(ROOT/'results/stage1/reference_rf.joblib');rf.n_jobs=a.threads;rp=np.stack([rf.predict_proba(features(x.astype('float32')/255).reshape(-1,7))[:,1].reshape(256,256).astype('float32') for x in data[0]])
   np.savez(OUT/f'{fn}_cache.npz',ids=frame.id.to_numpy(),region=frame.region.to_numpy(dtype='U'),x=data[0],y=data[1],v=data[2],w=data[3],rf=rp)
 meta=dict(model=a.model,epochs=a.epochs,seed=a.seed,training_tiles=len(tr),calibration_tiles=len(cal),validation_tiles=len(val),mean=mean.tolist(),std=std.tolist(),area_lambda=lam,crop=crop,parameters=sum(p.numel() for p in net.parameters()),runtime_seconds=time.monotonic()-t0,notes=['Only train, calibration, validation imagery read. Fixed epochs; no final test.','Same initialization, crop geometry, optimizer and schedule; only area term differs.','Area term on sampled training crops, not entire tiles.','Class 1 semantics provisional; fourth optical channel excluded; suspected padding mask conditional.'])
 (OUT/f'{a.model}_info.json').write_text(json.dumps(meta,indent=2));print(meta,flush=True)
if __name__=='__main__':main()
