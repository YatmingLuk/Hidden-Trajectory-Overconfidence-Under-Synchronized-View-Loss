"""One dated Tampere walk: two reference candidates and one audited phone stream."""
from pathlib import Path
import argparse,json
from pmsd.remote_zip import fetch_ranges

PREFIX='Android_GNSS_Dataset_Hervanta'
URL='https://zenodo.org/records/8340005/files/Android_GNSS_Dataset_Hervanta.zip?download=1'
SIZE=670530684
S2=[
'readme.md',
'S2_dynamic_campus/raw/log_SamsungA52_20230811101903.txt',
'S2_dynamic_campus/_reference/rover/NMND17420010S_2023-08-11_07-29-33.pos',
'S2_dynamic_campus/_reference/rover/NMND17420010S_2023-08-11_07-40-20.pos',
]
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--manifest',type=Path,required=True);a=p.parse_args()
    r=fetch_ranges(URL,SIZE,[PREFIX+'/'+i for i in S2],a.out_dir,max_bytes=4*1024**2)
    a.manifest.write_text(json.dumps(dict(source=URL,license='CC-BY-4.0',**r),indent=2)+'\n')
