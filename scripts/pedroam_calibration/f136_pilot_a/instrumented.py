"""Source-only frozen-context screen on separate instrumented Vienna forest walks."""
import collections, json,sys
from pathlib import Path
import pilot_a as A
P='e6e4fa89e35682a1c2a92149622e0fb4a03e2a5b420d0f90d89ce0337d166a7a'
FIT='582740751434a15d01df2c30444cf0e1da0a9bc4fb2ca16e2c9f287c3062810a'
W={'11':'13_52_42','12':'14_01_59'}
def bind(n):
    A.PHONE=f'dataset_forest_area/dataset_{n}/Google Pixel 9 Pro/gnss_log_2026_09_22_{W[n]}.txt'
    A.REF=f'dataset_forest_area/dataset_{n}/RTK_points.txt'
def run(weights,out):
    assert A.digest(Path(__file__).with_name('instrumented_protocol.txt'))==P and A.digest(weights)==FIT
    fit=json.loads(Path(weights).read_text())['fit'];m={};locks={}
    for n in W:
        bind(n);root=Path('forest'+n)
        r,c,meta=A.held_rows(root,fit)
        q=collections.Counter(x['context'] for x in r if x['sign']==1)
        info=dict(counts=c,metadata=meta,context=[q[0],q[1]],passed=min(q[0],q[1])>=5)
        m[n]=info;locks[n]=r
        print(n,info,flush=True)
    passing=sorted((n for n in W if m[n]['passed']),key=lambda n:(-min(m[n]['context']),-sum(m[n]['context']),n))
    sel=passing[0] if passing else None
    h=None
    if sel:
        bind(sel);root=Path('forest'+sel)
        d=dict(code_sha256=A.digest(A.__file__),fit=fit,holdout_hashes={p:A.digest(root/p) for p in (A.PHONE,A.REF)},
           metadata=m[sel]['metadata'],native_support=m[sel]['counts'],source_compare={},forecasts=locks[sel],selection=sel)
        A.dump(d,'instrumented_lock_private.json');h=A.digest('instrumented_lock_private.json')
    A.dump(dict(candidates=m,selection=sel,selected_lock_sha256=h,reference_positions_opened=False),out)
    print('selection',sel,h)
if __name__=='__main__':
    if sys.argv[1]=='screen':run(*sys.argv[2:])
    elif sys.argv[1]=='score':
        n,lock,h,out=sys.argv[2:];assert json.loads(Path(lock).read_text())['selection']==n
        bind(n);A.evaluate('forest'+n,lock,h,out)
