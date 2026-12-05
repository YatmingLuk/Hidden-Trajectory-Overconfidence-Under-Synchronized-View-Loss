"""Publish timestamp-support counts without the locked position values."""
import sys,json,hashlib,collections
from pathlib import Path
a=Path(sys.argv[1]);p=json.loads(a.read_bytes());rows=p['attempts'];runs=[];run=[]
for x in rows+[dict(status='sentinel')]:
 if x['status']=='observed':
  run.append(x['elapsed_log_s']);continue
 if run:
  runs.append(dict(n=len(run),begin_s=run[0],end_s=run[-1],duration_s=run[-1]-run[0]));run=[]
out=dict(track_sha256=hashlib.sha256(a.read_bytes()).hexdigest(),status_counts=dict(collections.Counter(x['status'] for x in rows)),
         seed_count=p['seed_count'],last_accepted_elapsed_s=max(x['elapsed_log_s'] for x in rows if x['status']=='observed'),
         permanent_stop_elapsed_s=rows[-1]['elapsed_log_s'],
         longest_contiguous_run=max(runs,key=lambda x:x['n']),source_static_voxels=p['static_voxels'],
         intervals=[{k:v for k,v in x.items() if k!='t_native_ns'} for x in rows])
Path(sys.argv[2]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
