"""Check F134 source predictions agree with the original F116 aggregation."""
import json,sys
from pathlib import Path
a=json.loads(Path(sys.argv[1]).read_text())
b=json.loads(Path(sys.argv[2]).read_text())
rr=[]
for w,values in b['source_walks'].items():
    for k,groups in values['groups'].items():
        side,arm=k.split('/');i=['coarse','sync','offset'].index(arm)
        g=groups['all']; f=a['source_loo'][w]['summary'][side+'/all']['forecasts']['revisions']
        rr.extend([abs(g['coarse_brier']-f['brier'][0]),abs(g['rich_brier']-f['brier'][i]),abs(g['mean_revision']-f['revisions'][i-1])])
assert max(rr)<1e-11
Path(sys.argv[3]).write_text(json.dumps(dict(compared_metrics=len(rr),max_abs_discrepancy=max(rr)),indent=2)+'\n')
