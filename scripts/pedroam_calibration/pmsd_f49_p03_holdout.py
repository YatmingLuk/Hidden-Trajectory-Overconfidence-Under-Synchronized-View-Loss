"""New ordinary walking holdout for two date-disjoint, immutable pads."""
import argparse, csv, json
from pathlib import Path
import torch
from scripts.pedroam_calibration.pmsd_f47_calibration_only import data_windows
from scripts.pmsd_native_sequence_pilot import (EXPECTED,SEEDS,batch_predict,model_fit,
    setup,sha,training,windows)
from scripts.pmsd_real_neural_pilot import score
from scripts.pmsd_tampere_reference_reveal import read
from scripts.pmsd_tampere_sequence_replay import state_digest
from scripts.pmsd_three_arm_fit import fit_inputs
from scripts.pmsd_vienna_sparse_fit_support import preflight

def main():
    p=argparse.ArgumentParser()
    p.add_argument("data",type=Path)
    d=p.parse_args().data
    pad=Path("results/pedroam_calibration/F47_three_block_calibration.json")
    assert sha(pad)=="00b662ac47055ef40be5042b600a5d358ba8bb4332624c1fce4d2466197e0546"
    blocks=read(pad)
    assert blocks["windows"]=={"S1":9,"P04":12,"P01":23}
    c=read(d/"P03_flp_8.json")
    # Direct cross-app time witness, with thresholds fixed to the sub-2 ms
    # range established for supported F36/F46 release sessions.
    assert c["unique_same_rounded_gps_coordinate_count"]>0
    assert c["unfiltered_cross_app_time_differences"]["absolute_ms_p95_max"][1]<=2
    a=read(d/"P03_support.json")
    n=a["technical_screen"]["exact_support"]["mirrored_magnitude"]
    assert n>0 and a["participant_code"]=="P03"
    raw=data_windows(d/"p03.zip","P03",a["members"],n)
    t=d/"vienna"; ex={}
    ref=read("results/pmsd_three_arm_fit.json")
    assert preflight(t,ex)==ref["source"]
    archived=read("results/pmsd_mirrored_real_scores.json")["symmetric_offsets_only"]["cohorts"]["vienna_r16"]["archived_support"]
    src={k:windows(setup(t,k),archived[k]) for k in EXPECTED}
    assert sum(map(len,src.values()))==28
    torch.set_num_threads(2); torch.use_deterministic_algorithms(True)
    plans={"continuous_only":training(src),"three_arm":fit_inputs(src,ex)}
    rows=[]
    for x in blocks["results"]:
        k=(x["architecture"],x["seed"],x["recipe"])
        m=model_fit(k[0],"full",k[1],*plans[k[2]])
        assert state_digest(m)==x["state_sha256"]
        preds=batch_predict(m,raw,"full")
        h0,h1=(x[k] for k in ("s1_pad_m","s1_p04_pad_m"))
        s0,s1=score(preds,h0),score(preds,h1)
        for sign in ("earlier","later"):
            for arm in ("sync","shifted"):
                old,new=s0[sign][arm],s1[sign][arm]
                assert old[2]==new[2] and new[0]<=old[0] and new[1]<old[1]
                g={"seed":k[1],"architecture":k[0],"recipe":k[2],"sign":sign,"arm":arm,"windows":n}
                for ix,col in enumerate(("coverage","width_m","median_mae_m","interval_score_m")):
                    g.update({"s1_"+col:old[ix],"s1_p04_"+col:new[ix],"delta_"+col:new[ix]-old[ix],
                              "s1_sync_minus_shift_"+col:s0[sign]["delta"][ix],
                              "s1_p04_sync_minus_shift_"+col:s1[sign]["delta"][ix]})
                rows.append(g)
    assert len(rows)==48
    with (d/"F49_P03_grouped_scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("PASS: 12 matched frozen state hashes; 48 grouped scores; both older pads immutable.")
if __name__=="__main__": main()
