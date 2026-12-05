"""Apply the pre-scored decision lock, then publish scalar results only."""
import hashlib,json,sys
from pathlib import Path
from score import score

if __name__=='__main__':
 anchor,decision,expected=sys.argv[1:4]
 anchor=Path(anchor);decision=Path(decision)
 d=json.loads(decision.read_text())
 # The decision digest is recorded by selector.py before this command.
 assert hashlib.sha256(decision.read_bytes()).hexdigest()==expected
 assert d['selector_sha256']=='bf6505517cb00d215c281599d8482a737225b9e7b081a56d2835c836b4ed6a3f'
 s=score(anchor,d['input_lock_sha256'],30)
 scores=s['scores_m_by_arm']
 keep={'before':'near_before','after':'near_after'}
 s['policy_scores_m']={name:scores[keep[arm]] for name,arm in d['choices'].items()}
 v=s['policy_scores_m']; s['candidate_minus_baseline_m']={
  k:{q:None if val is None else val-v[k][q] for q,val in v['candidate'].items()} for k in ('closest','most_returns')}
 for v in d['metrics'].values():del v['prediction']
 a=json.loads(anchor.read_text())
 s.update(decision_lock_sha256=expected,decision=d,bag_name=a['bag_name'],target_elapsed_s=a['target_elapsed_s'],class_id=a['selected_class'])
 Path(sys.argv[4]).write_text(json.dumps(s,sort_keys=True,indent=2,allow_nan=False)+'\n')
 print(s['policy_scores_m'],s['candidate_minus_baseline_m'])
