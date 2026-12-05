import numpy as np
import xml.etree.ElementTree as ET
from pathlib import Path
from math import cos,sin
class Cam:
 def __init__(self,p):
  t=ET.parse(p).getroot()
  def read(tag,key): return float(t.find(tag).get(key))
  g,i,e='Geometry','Intrinsic','Extrinsic'
  self.c=np.array([read(i,'cx'),read(i,'cy')])
  self.sensor=np.array([read(g,'dpx')/read(i,'sx'),read(g,'dpy')])
  self.scale=np.array([360/read(g,'width'),288/read(g,'height')])
  self.f,self.k=read(i,'focal'),read(i,'kappa1')
  a,b,c=[read(e,k) for k in ['rx','ry','rz']]
  x=np.array([[1,0,0],[0,cos(a),-sin(a)],[0,sin(a),cos(a)]])
  y=np.array([[cos(b),0,sin(b)],[0,1,0],[-sin(b),0,cos(b)]])
  z=np.array([[cos(c),-sin(c),0],[sin(c),cos(c),0],[0,0,1]])
  self.R=z@y@x
  self.T=np.array([read(e,k) for k in ['tx','ty','tz']])
 def ground(self,p):
  d=(np.array(p)/self.scale-self.c)*self.sensor
  q=np.r_[d*(1+self.k*(d@d)),self.f]
  ray=self.R.T@q; center=-self.R.T@self.T
  depth=-center[2]/ray[2]
  if depth<=0: raise ValueError('ground behind camera')
  return (center+depth*ray)[:2]
 def image(self,w):
  q=self.R@np.r_[w,0]+self.T
  u=self.f*q[:2]/q[2]; ru=np.linalg.norm(u); rd=ru
  for _ in range(12): rd-=(rd+self.k*rd**3-ru)/(1+3*self.k*rd**2)
  return (self.c+(u*(rd/ru) if ru else u)/self.sensor)*self.scale
import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from zipfile import ZipFile
from scripts.pedroam_calibration.pmsd_f70_optical_score import score_fixture


def run(root, marks):
    with ZipFile(root/'tsai.zip') as f:
        cams = [Cam(f.open(f'terrace-tsai-c{i}.xml')) for i in range(4)]
    def discrepancy(points):
        rows = []
        for (i,p),(j,q) in combinations(sorted((int(k),v) for k,v in points.items()), 2):
            a,b = cams[i].ground(p),cams[j].ground(q)
            rows.append(dict(cameras=[i,j], distance_m=float(np.linalg.norm(a-b)/1000),
                             directional_reprojection_px=[float(np.linalg.norm(cams[j].image(a)-q)),
                                                          float(np.linalg.norm(cams[i].image(b)-p))]))
        return rows
    a,b = [{int(f)//2:cams[c].ground(p)/1000 for f,p in marks['input'][str(c)].items()} for c in (1,2)]
    s,e,at=55,95,75
    origin=(a[s]+b[s])/2
    chord=(a[e]+b[e])/2-origin
    length=float(np.linalg.norm(chord))
    u=chord/length
    project=lambda p:float((p-origin)@u)
    ref = {}
    for c, (x1,y1,x2,y2) in marks['reference_boxes'].items():
        xy=[project(cams[int(c)].ground(p)/1000) for p in product((x1,x2),(y1,y2))]
        ref[c]=[min(xy),max(xy)]
    lo=min(pos[0] for pos in ref.values())
    hi=max(pos[1] for pos in ref.values())
    bounds={'heldout_view_envelope':(lo,hi),'envelope_plus_0p30m':(lo-.30,hi+.30)}
    adjacent = {}
    for c, by_index in marks.get('adjacent_reference_boxes', {}).items():
        adjacent[c] = {}
        for f, (x1,y1,x2,y2) in by_index.items():
            xy = [project(cams[int(c)].ground(p)/1000)
                  for p in product((x1,x2),(y1,y2))]
            adjacent[c][f] = [min(xy),max(xy)]
    if adjacent:
        assert set(adjacent)==set(ref)
        assert all(set(r)=={'148','149','150','151','152'} for r in adjacent.values())
        assert all(r['150']==ref[c] for c,r in adjacent.items())
        spans=[v for by_frame in adjacent.values() for v in by_frame.values()]
        bounds['heldout_plus_minus_2_frames']=(min(v[0] for v in spans),max(v[1] for v in spans))
    lock=dict(endpoints=[s,e],target=at,sync_hide=[65,70,75,80,85],
              signed_index_shifts=[-1,1],half_width_m=.4)
    result=score_fixture(dict(chord_m=length,input_A_along_m={f:project(x) for f,x in a.items()},
                             input_B_along_m={f:project(x) for f,x in b.items()}, lock=lock,
                             target_ranges_m=bounds,
                             matching_view_distances_m=[float(np.linalg.norm(a[f]-b[f])) for f in sorted(set(a)&set(b))]))
    for view in result['inputs_observed_frames']:
        result['inputs_observed_frames'][view]=[2*f for f in result['inputs_observed_frames'][view]]
    for arm in result['arms'].values():
        for key in ('A_used','B_used'):
            arm[key]=[2*f for f in arm[key]]
    result['scope']='One EPFL Terrace optical walking episode, assessed against C0 and C3 shoe support.'
    result['sensitivities']='The extra 0.30 m along-chord expansion is a stress case, not a validated bound.'
    return dict(input_sha256={x.name:sha256(x.read_bytes()).hexdigest() for x in sorted(root.glob('cam?.avi'))+ [root/'tsai.zip']},
                static_tripod=discrepancy(marks['tripod']),same_index_foot_proxies=discrepancy(marks['support']),
                heldout_chord_spans_m=ref, adjacent_reference_chord_spans_m=adjacent, results=result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description='Read native-pixel marks on the EPFL Terrace archive and score a frozen paired optical contrast.')
    p.add_argument('archive',type=Path)
    p.add_argument('marks',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.archive,json.loads(a.marks.read_text())),indent=2,allow_nan=False)+'\n')
