"""Frozen source-only Transformer/BiGRU PMSD pilot on paired synthetic coupling."""
import json
import math
import platform
import time
import torch
from torch import nn

SEEDS=(241001,241002,241003)
NTRAIN,NCAL,NTEST=3072,1536,8192
EPOCHS=18
BATCH=192
KNAMES=("sync","earlier","later")
WNAMES=("source","earlier_restores","both_remove")
TAU=torch.tensor([.05,.5,.95])
WEIGHT=torch.tensor([.5,.25,.25])
Z90=1.6448536269514722

def generate(g,n):
    v=torch.randn(n,24,generator=g)
    a,e,b=v[:,0],v[:,1],v[:,2:]
    cells=torch.arange(1,23)
    masks=torch.stack([(cells>=lo)&(cells<=hi) for lo,hi in ((7,16),(5,14),(9,18))])
    assert masks[:,11].all() and (masks.sum(-1)==10).all()
    assert ((masks[0]&~masks[1:]).sum(-1)==2).all()
    keep=~masks
    x=torch.stack((a[:,None,None].expand(-1,3,22),
                   b[:,None,:].masked_fill(masks,0),keep.expand(n,-1,-1),
                   keep[0].expand(n,3,-1)),dim=-1)
    shift=lambda i,j,c: c*(b[:,i-1]+b[:,j-1])
    rar=.6/math.sqrt(2)
    s1,s2,s3,s4=shift(7,8,rar),shift(15,16,rar),shift(5,6,.3),shift(17,18,.3)
    c=.4*a
    y=c[:,None]+.8*e[:,None]+torch.stack((s1,s2,s3+s4),dim=1)
    oc=c[:,None,None]+torch.stack((torch.stack((s1*0,s1*0,s1),1),
                                 torch.stack((s2*0,s2,s2*0),1),
                                 torch.stack((s3+s4,s4,s3),1)),dim=1)
    os=torch.tensor([[1,1,.64],[1,.64,1],[.64,.82,.82]]).sqrt()
    return x,y,oc,os

class SequenceModel(nn.Module):
    def __init__(self,arch):
        super().__init__()
        self.arch=arch
        if arch=="transformer":
            self.inp=nn.Linear(4,16)
            self.pos=nn.Parameter(.03*torch.randn(22,16))
            self.core=nn.TransformerEncoderLayer(16,4,dim_feedforward=32,dropout=0,
                                                 activation="gelu",batch_first=True)
            self.out=nn.Linear(16,3)
        elif arch=="bigru":
            self.core=nn.GRU(4,16,batch_first=True,bidirectional=True)
            self.out=nn.Linear(32,3)
        else:
            raise ValueError(arch)

    def forward(self,x):
        if self.arch=="transformer":
            z=self.core(self.inp(x)+self.pos)
        else:
            z,_=self.core(x)
        return self.out(z[:,11,:])

def predict(m,x):
    with torch.no_grad():
        return torch.cat([m(chunk.reshape(-1,22,4)).sort(-1).values.reshape(-1,3,3)
                          for chunk in x.split(512)])

def pad(q,y):
    s=torch.maximum(q[...,0]-y[:,None],y[:,None]-q[...,2]).clamp_min(0).flatten()
    w=WEIGHT.expand(len(y),-1).flatten()
    ind=s.argsort()
    return float(s[ind][torch.searchsorted(w[ind].double().cumsum(0),.90*len(y))])

def adjust(q,a):
    return q+q.new_tensor([-a,0,a])

def evaluate(q,y):
    err=y[:,None]-q[:,:,1]
    lo,hi=q[:,:,0],q[:,:,2]
    cov=(y[:,None]>=lo)&(y[:,None]<=hi)
    width=hi-lo
    interval=width+20*((lo-y[:,None]).clamp_min(0)+(y[:,None]-hi).clamp_min(0))
    per=torch.stack((cov.float(),err.abs(),width,interval),dim=-1).double().mean(0)
    contrast=[]
    for arm in (1,2):
        d=per[0]-per[arm]
        cross=per[0,2]*per[arm,1]-per[arm,2]*per[0,1]
        contrast.append({"delta":d.tolist(),"width_error_cross_product":float(cross),
                         "directional_joint":bool(d[0]<0 and d[1]>0 and cross<0)})
    return {"by_arm":per.tolist(),"coverage_minus_nominal":(per[:,0]-.90).tolist(),
            "sync_minus_shift_earlier_later":contrast}

def run(seed):
    g=torch.Generator().manual_seed(seed)
    tr,ty,_,_=generate(g,NTRAIN)
    ca,cy,_,_=generate(g,NCAL)
    te,y,oc,os=generate(g,NTEST)
    out={}
    for arch in ("transformer","bigru"):
        torch.manual_seed(seed+11)
        m=SequenceModel(arch)
        opt=torch.optim.AdamW(m.parameters(),lr=.002,weight_decay=.0001)
        pg=torch.Generator().manual_seed(seed+23)
        for _ in range(EPOCHS):
            m.train()
            for ids in torch.randperm(NTRAIN,generator=pg).split(BATCH):
                q=m(tr[ids].reshape(-1,22,4)).reshape(-1,3,3)
                delta=ty[ids,0,None,None]-q
                loss=(torch.maximum(TAU*delta,(TAU-1)*delta)*WEIGHT[:,None]).sum(1).mean()
                opt.zero_grad()
                loss.backward()
                opt.step()
        m.eval()
        a=pad(predict(m,ca),cy[:,0])
        q=predict(m,te)
        out[arch]={"parameters":sum(p.numel() for p in m.parameters()),
                   "source_pooled_additive_pad":a,
                   "worlds":{w:{"raw":evaluate(q,y[:,i]),"padded":evaluate(adjust(q,a),y[:,i])}
                             for i,w in enumerate(WNAMES)}}
    shared=.4*te[:,0,0,0].unsqueeze(1).expand(-1,3)
    assert torch.equal(shared[:,0],shared[:,1]) and torch.equal(shared[:,0],shared[:,2])
    eq=shared.unsqueeze(-1)+shared.new_tensor([-Z90,0,Z90])
    out["endpoint_only_A_scalar"]={w:evaluate(eq,y[:,i]) for i,w in enumerate(WNAMES)}
    out["world_aware_oracle"]={w:evaluate(oc[:,i,:,None]+os[i,:,None]*te.new_tensor([-Z90,0,Z90]),y[:,i])
                              for i,w in enumerate(WNAMES)}
    return out

if __name__=="__main__":
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    now=time.monotonic()
    results={s:run(s) for s in SEEDS}
    print(json.dumps({"scope":"Controlled synthetic ML diagnostic, not native or field data",
        "python":platform.python_version(),"pytorch":torch.__version__,"seed":SEEDS,
        "train_cal_test":(NTRAIN,NCAL,NTEST),"epochs":EPOCHS,"batch":BATCH,"arms":KNAMES,
        "metric_order":("coverage","MAE","width","90pct_interval_score"),"results":results},indent=2,allow_nan=False))
    print(f"seconds: {time.monotonic()-now:.2f}",file=__import__("sys").stderr)
