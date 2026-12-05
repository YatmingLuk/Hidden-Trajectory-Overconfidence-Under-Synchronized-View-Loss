"""Frozen S8 diagnostic: choose one inner anchor using visible observations only."""
from pathlib import Path
import numpy as np, json, sys, hashlib
ARMS={'before':(1,3),'after':(0,2),'outer_only':(0,3),'both_inner':(1,2)}
RULE='kinematic-curvature-plus-propagated-MAD-v1'
def choose(rows):
 t=np.array([a['t_s'] for a in rows])
 p=np.array([a['position'][:2] for a in rows])
 s=np.array([a['spread_m'] for a in rows]);n=np.array([a['n'] for a in rows])
 assert t[0]<t[1]<0<t[2]<t[3] and np.all(s>=0) and np.all(n>=8)
 vl=(p[1]-p[0])/(t[1]-t[0]);vr=(p[3]-p[2])/(t[3]-t[2])
 acceleration=np.linalg.norm(vr-vl)/(np.mean(t[2:])-np.mean(t[:2]))
 metrics={}
 for name,(i,j) in ARMS.items():
  wl=t[j]/(t[j]-t[i]);wr=-t[i]/(t[j]-t[i])
  # Constant acceleration yields exact secant bias factor |ti*tj|/2.
  b=acceleration*abs(t[i]*t[j])/2
  v=(wl*s[i])**2+(wr*s[j])**2
  metrics[name]=dict(curvature_proxy_m2=float(b*b),scatter_proxy_m2=float(v),total_proxy_m2=float(b*b+v),prediction=(wl*p[i]+wr*p[j]).tolist())
 names=['before','after']
 picks={'closest':names[int(abs(t[2])<abs(t[1]))],
  'most_returns':names[int((n[2],-abs(t[2]))>(n[1],-abs(t[1])))],
  'candidate':min(names,key=lambda k:metrics[k]['total_proxy_m2']),
  'geometry_only':min(names,key=lambda k:metrics[k]['curvature_proxy_m2']),
  'scatter_only':min(names,key=lambda k:metrics[k]['scatter_proxy_m2'])}
 return dict(elapsed=[float(x) for x in t],return_counts=n.tolist(),radial_MAD_m=s.tolist(),
       acceleration_proxy_mps2=float(acceleration),metrics=metrics,choices=picks)
def main():
 path=Path(sys.argv[1]);a=json.loads(path.read_text())
 rows=a['anchors'][a['selected_class']]['anchors']
 out=choose(rows)
 out.update(rule=RULE,input_lock_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),selector_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 p=Path(sys.argv[2]);p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
 print(out['choices'],out['acceleration_proxy_mps2'],hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
