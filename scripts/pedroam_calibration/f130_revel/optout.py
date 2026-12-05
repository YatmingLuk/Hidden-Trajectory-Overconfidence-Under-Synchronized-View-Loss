"""Add outer endpoints to the unchanged F129 visible-only risk rule."""
import hashlib,json,sys
from pathlib import Path
from selector import choose
from score import score
RECIPE_HASH='bf6505517cb00d215c281599d8482a737225b9e7b081a56d2835c836b4ed6a3f'
PROTOCOL_HASH='606cacdd0a31cbbfaf9c074cbfeaf0fe1efbc9b593a0de51cc30bec6ab1fc6b1'
def freeze(anchor,p):
 a=json.loads(anchor.read_text())
 assert hashlib.sha256(Path(__file__).with_name('protocol.txt').read_bytes()).hexdigest()==PROTOCOL_HASH
 assert hashlib.sha256(Path(__file__).with_name('selector.py').read_bytes()).hexdigest()==RECIPE_HASH
 d=choose(a['anchors'][a['selected_class']]['anchors'])
 d['choices']['optout']=min(('outer_only','before','after'),key=lambda arm:d['metrics'][arm]['total_proxy_m2'])
 d['choices']['always_keep']='outer_only'
 d['input_lock_sha256']=hashlib.sha256(anchor.read_bytes()).hexdigest()
 d['protocol_sha256']=PROTOCOL_HASH
 p.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
 return dict(choices=d['choices'],decision_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),anchor_sha256=d['input_lock_sha256'])
def evaluate(anchor,decision,expected,p):
 d=json.loads(decision.read_text())
 assert hashlib.sha256(decision.read_bytes()).hexdigest()==expected and d['protocol_sha256']==PROTOCOL_HASH
 a=json.loads(anchor.read_text())
 s=score(anchor,d['input_lock_sha256'],30)
 amap={'before':'near_before','after':'near_after','outer_only':'outer_only'}
 p_scores={k:s['scores_m_by_arm'][amap[v]] for k,v in d['choices'].items()}
 for v in d['metrics'].values():del v['prediction']
 diff={}
 for k in ('closest','most_returns','always_keep','candidate'):
  diff[k]={q:None if m is None else m-p_scores[k][q] for q,m in p_scores['optout'].items()}
 s.update(decision=d,lock_sha256=expected,policies=p_scores,optout_minus=diff,bag=a['bag_name'],centre_s=a['target_elapsed_s'])
 p.write_text(json.dumps(s,indent=2,sort_keys=True,allow_nan=False)+'\n')
 return dict(choices=d['choices'],nominal={k:v['0'] for k,v in p_scores.items()},nominal_diff={k:v['0'] for k,v in diff.items()})
if __name__=='__main__':
 cmd=sys.argv[1]
 if cmd=='freeze': print(freeze(*map(Path,sys.argv[2:])))
 elif cmd=='evaluate':
  a,d,h,p=sys.argv[2:]
  print(evaluate(Path(a),Path(d),h,Path(p)))
 else: raise ValueError(cmd)
