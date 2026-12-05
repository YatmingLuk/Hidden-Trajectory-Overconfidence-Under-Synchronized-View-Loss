import bisect, collections as C, hashlib, json, re, sys
from decimal import Decimal
from pathlib import PurePosixPath
from zipfile import ZipFile

URL="https://zenodo.org/records/17087349"
MD5="e2d7c6101e9565d857abf228d52c93f4"

def digest(p,algo):
    with open(p,"rb") as f:return hashlib.file_digest(f,algo).hexdigest()

def scan(p):
    assert digest(p,"md5")==MD5
    mc=C.Counter();tc=C.Counter();name_rows={}; formats=C.defaultdict(C.Counter)
    with ZipFile(p) as z:
        files=[m for m in z.infolist() if not m.is_dir() and "__MACOSX" not in m.filename]
        kinds=C.Counter(PurePosixPath(m.filename).suffix.lower() for m in files)
        for m in files:
            b=PurePosixPath(m.filename).name
            if not re.search(r"(training|testing|scoring)trial\d+",m.filename,re.I) or not b.lower().endswith(".txt"):continue
            md=hashlib.sha256()
            c=C.Counter()
            timing=C.defaultdict(list); declared=set()
            with z.open(m) as f:
                for ln in f:
                    md.update(ln)
                    if ln.lstrip()[:1] in (b'%',b'#'):
                        declared.update(x.decode() for x in re.findall(rb"(IMUE|IMUX|IMUI);",ln))
                        continue
                    parts=ln.split(b";")
                    field=parts[0].strip()
                    if len(parts)>1 and re.fullmatch(rb"[A-Za-z][A-Za-z0-9_]{1,24}",field):
                        k=field.decode("ascii")
                        c[k]+=1
                        formats[k][len(parts)]+=1
                        if k in {"POSI","ACCE","GNSS"} and "TrainingTrial31" in m.filename:
                            timing[k].append(int(Decimal(parts[1].decode())*10**9))
            name_rows[m.filename]=dict(bytes=m.file_size,sha256=md.hexdigest(),tags=dict(c))
            name_rows[m.filename]["external_imu_schema_labels"]=sorted(declared)
            if timing:
                r=sorted(set(timing["POSI"]))
                detail=dict(reference_timestamps=len(r),
                            min_reference_gap_s=(min(v-u for u,v in zip(r,r[1:]))/10**9 if len(r)>1 else None))
                if r and timing["GNSS"] and timing["ACCE"]:
                    ns=10**9
                    lo=max(min(timing["GNSS"]),min(timing["ACCE"]),r[0])
                    hi=min(max(timing["GNSS"]),max(timing["ACCE"]),r[-1])
                    mids=list(range((lo//ns+43)*ns,hi-12*ns+1,24*ns))
                    def close(t):
                        i=bisect.bisect_left(r,t)
                        return i<len(r) and (r[i]==t or (i>0 and r[i]-r[i-1]<=1250000000))
                    detail.update(native_candidate_windows=len(mids),
                                  sparse_midpoint_time_matches=sum(close(t) for t in mids))
                name_rows[m.filename]["training31_timing_only"]=detail
            mc.update(c.keys());tc.update(c)
        mats=[m.filename for m in files if m.filename.lower().endswith(".mat")]
        pars=[m for m in files if "readlogfile" in m.filename.lower() and m.filename.lower().endswith(".m")]
        parsers={}
        for m in pars:
            raw=z.read(m)
            s=raw.decode("utf-8-sig",errors="replace")
            mat=re.findall(r"^\s*case\s+'([^']+)'",s,re.M)
            parsers[m.filename]=dict(sha256=hashlib.sha256(raw).hexdigest(),case_labels=sorted(set(mat)),
                   lines_mentioning_distinct_imu=[v.strip() for v in s.splitlines()
                   if re.search(r"IMUE|MIMU|XSEN|foot|external|BLE IMU|inertial elements",v,re.I)][:30])
        waypoint_files={}
        for m in files:
            b=PurePosixPath(m.filename).name
            if b.lower().endswith(".tra") or (b.upper().startswith("GT_") and b.lower().endswith(".csv")):
                with z.open(m) as f:
                    waypoint_files[m.filename]=dict(bytes=m.file_size,nonempty_lines=sum(bool(x.strip()) for x in f))
        refs=[m.filename for m in files if re.search(r"ground.?truth|dense|IMUE|MIMU|foot|ZUPT|referen|realpos",m.filename,re.I)]
        return dict(record=URL,archive_md5=MD5,archive_sha256=digest(p,"sha256"),files=len(files),extensions=dict(kinds),
                    log_count=len(name_rows),logs=name_rows,rows_by_tag=dict(tc),files_by_tag=dict(mc),
                    field_counts_by_tag=formats,parsers=parsers,mat_member_names=mats,
                    name_matches_reference_or_external_imu=refs,waypoint_file_cardinality=waypoint_files,midpoint_coordinates_interpreted=False)
if __name__=="__main__":
    _,p,o=sys.argv
    result=scan(p)
    with open(o,"w") as f: json.dump(result,f,sort_keys=True,indent=2);f.write("\n")
    print(result["files"],result["log_count"],result["files_by_tag"])
