from tempfile import TemporaryDirectory
from pathlib import Path
from datetime import datetime, timezone
from unittest import TestCase
import numpy as np
from pmsd.tampere import NS
from scripts.vienna_pilot import windows
from scripts.vienna_winter import read_ref, NAV, PHASE, CODE

class TestWinter(TestCase):
    def test_leica_explicit_tab_schema_and_winter_timezone(self):
        header="Point Role\tEasting\tNorthing\tDate/Time\tCQ 2D\n"
        rows=[]
        for i in range(120):
            row=datetime.fromtimestamp(1765894172+i,tz=timezone.utc)
            rows.append(f"{PHASE}\t1\t2\t{row.strftime('%d.%m.%Y %H:%M:%S')}\t0.05")
        with TemporaryDirectory() as d:
            f=Path(d)/"ref.tsv"
            f.write_text(header+"\n".join(rows))
            times,xy,r,cq=read_ref(f)
            self.assertEqual(times[0],(1765894172-3600)*NS)
            self.assertEqual(r[0],PHASE)
            self.assertAlmostEqual(cq[0],.05)
            f.write_text(f.read_text().replace(PHASE,"unknown_role",1))
            with self.assertRaisesRegex(ValueError,"unidentified"):
                read_ref(f)

    def test_navigation_never_enters_rtk_gate(self):
        t=np.arange(80,dtype=np.int64)*NS
        xy=np.column_stack((np.arange(80),np.zeros(80)))
        roles=np.full(80,PHASE)
        roles[43]=NAV
        roles[55]=CODE
        cov=np.where(np.isin(roles,[PHASE,CODE]),PHASE,"excluded_navigation")
        a,_=windows(t,t,t,xy,cov,(0,int(t[-1])),True,required_role=PHASE)
        self.assertEqual(a["eligible"],1)
        self.assertEqual(a["code_reference_touch"],1)
