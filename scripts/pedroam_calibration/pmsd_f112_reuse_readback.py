"""Read two hash-bound navigation guides and make small exact method witnesses."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
import plistlib
from xml.etree import ElementTree
from zipfile import ZipFile

HASHES = {
    '2187': 'fcd3d965d1d246fff5a1c9b0d97decde8f19d49688626458228372cf4f66c714',
    '2184': '98f277561e0214a877275ed3d666a5d36ef2f2221a9292ca2d48455dba299303',
}


def tag(e):
    return e.tag.rsplit('}',1)[-1]


def distance(a,b):
    x,y=map(math.radians,a)
    u,v=map(math.radians,b)
    q=math.sin((v-y)/2)**2+math.cos(y)*math.cos(v)*math.sin((u-x)/2)**2
    return 2*6371008.8*math.asin(math.sqrt(q))


def read_guide(path,digest):
    assert sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as z:
        assert set(z.namelist())=={'RouteInfo.plist','Metadata.xml','GeoPoints.kml'}
        info=plistlib.loads(z.read('RouteInfo.plist'))
        kml=ElementTree.fromstring(z.read('GeoPoints.kml'))
    places={}
    for p in (i for i in kml.iter() if tag(i)=='Placemark'):
        c,=[i for i in p.iter() if tag(i)=='coordinates']
        xy=tuple(float(x) for x in c.text.strip().split(',')[:2])
        places[p.attrib['id']]=xy
    tree={p['mUUID']:p for p in info['RoutePoint']}
    order=[tree[k]['xGeoPoint'] for k in info['Route']['xRoutePoints']]
    assert set(order)==set(places)=={x['mUUID'] for x in info['GeoPoint']}
    points=[places[j] for j in order]
    tags=Counter(tag(x) for x in kml.iter())
    return dict(
        sha256=digest, guide_point_count=len(points),
        straight_gap_m=[round(distance(x,y),3) for x,y in zip(points,points[1:])],
        timed_track_tags=sorted(set(tags)&{'TimeStamp','TimeSpan','Track','when'}),
        kml_LineString_count=tags['LineString'],
        guide_point_types=[tree[k]['mPointType'] for k in info['Route']['xRoutePoints']],
        audio_members=len(info['AudioData'])),points


def average(v):
    return sum(v,F(0))/len(v)


def conditional_cdf():
    # Exceedance E=1{Y>z}; its true probability has the same tower identity as the CDF.
    # Two equally probable coarse contexts, with equally likely rich subcontexts.
    exact = [[F(3,5),F(4,5)],[F(1,5),F(2,5)]]
    c=[average(g) for g in exact]
    blind=[F(1,2)]*2
    conditional=[average(g)-m for g,m in zip(exact,blind)]
    pooled=average(conditional)
    # The unconditional centered binary moment identity is blind at p_coarse=1/2.
    moment=average([(pr-pc)**2-(pc*(1-pc)-pr*(1-pr))
                    for group,pc in zip(exact,blind) for pr in group])
    assert average([average(g)-pc for g,pc in zip(exact,c)])==0
    assert pooled==moment==0 and conditional==[F(1,5),F(-1,5)]
    return dict(coherent_conditional_cdf_residuals=[0,0],
        wrong_pooled_mean_residual=str(pooled),
        wrong_pooled_binary_moment_residual=str(moment),
        wrong_context_conditional_residuals=[str(x) for x in conditional])


def reliability():
    # Same observation times, masks and counts; known independent noise changes posterior variance.
    r=[F(1,4),F(4)]
    v=[1/(1+1/x) for x in r]
    assert v==[F(1,5),F(4,5)]
    return dict(unit_prior_variance=1,observation_noise_variance=[str(x) for x in r],
                exact_posterior_variance=[str(x) for x in v])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('indir',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    rec,points={},{}
    for k,h in HASHES.items():
        rec[k],points[k]=read_guide(a.indir/f'hongo-{k}.zip',h)
    data=dict(
        guide_archives=rec,
        exact_four_guide_points_in_reverse_order=points['2187']==points['2184'][::-1],
        mirrored_guide_endpoint_discrepancy_m=[round(distance(x,y),3)
            for x,y in ((points['2187'][0],points['2184'][-1]), (points['2187'][-1],points['2184'][0]))],
        method_witnesses=dict(conditional_cdf=conditional_cdf(),same_geometry_different_noise=reliability()))
    a.out.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
