"""Source-only neural ablation: equal inertial values with and without midpoint time."""
import argparse
import json
import platform
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

from pmsd.design import Grid, block, offsets
from scripts.vienna_score import NS, nearest, setup, target
from scripts.pedroam_calibration.f148_placebo import LOCK, WALKS, sha

VARIANTS = ("relative_time", "value_set", "position_only")
SEEDS = (17, 43, 83)
LEVELS = torch.tensor([.05, .50, .95])


def source_rows(raw, rig):
    g, a, r, pe, re, acc, _, dual, _, frame = setup(raw, rig)
    assert frame["pass"]
    rows = []
    for k_win, s in enumerate(sorted(dual)):
        grid = Grid(s, s + 24*NS, NS)
        ia, ib = (nearest(g, int(t)) for t in (s, s + 24*NS))
        if ia is None or ib is None:
            continue
        origin = pe[ia]
        chord = pe[ib] - origin
        length = np.linalg.norm(chord)
        if length < 2:
            continue
        axis = chord / length
        A, B = {}, {}
        for j in grid.domain:
            sel = (g >= s+j*NS) & (g < s+(j+1)*NS)
            A[j] = (pe[sel] - origin) @ axis - j*length/24
            sel = (a >= s+j*NS) & (a < s+(j+1)*NS)
            B[j] = np.linalg.norm(acc[sel], axis=1)
        w = set(block(grid, 10))
        assert grid.q in w
        opts = offsets(grid, tuple(sorted(w)), {j: x.tolist() for j, x in B.items()})
        mag = min(k for k in opts if k > 0 and -k in opts)
        pos = [length/24]
        for side in (-1, 1):
            z = [A[j] for j in grid.domain if j not in w and side*(j-grid.q)>0 and len(A[j])]
            pos += [float(np.median(np.concatenate(z))) if z else 0., float(bool(z))]
        y = float(target(r, re, s + 12*NS, origin, axis) - length/2)
        for sign in (-1, 1):
            shifted = set(opts[sign*mag][0])
            assert grid.q in shifted and len(w) == len(shifted)
            assert sum(len(B[j]) for j in w-shifted) == sum(len(B[j]) for j in shifted-w) > 0
            assert sum(bool(len(B[j])) for j in w-shifted) == sum(bool(len(B[j])) for j in shifted-w) > 0
            for arm, mask in (("sync", w), ("shift", shifted)):
                tok = [(np.log1p(len(B[j])), B[j].mean(), B[j].std(), (j-grid.q)/12)
                       for j in grid.domain if j not in mask and len(B[j])]
                assert tok and all(t[-1] != 0 for t in tok)
                rows.append((k_win, sign, arm, pos, tok, y))
    return rows


def tensors(rows, max_cells=22):
    p = torch.tensor([row[3] for row in rows], dtype=torch.float32)
    v = torch.zeros(len(rows), max_cells, 4)
    m = torch.zeros(len(rows), max_cells, 1)
    y = torch.tensor([row[5] for row in rows], dtype=torch.float32)
    for i, row in enumerate(rows):
        n = len(row[4])
        assert 0 < n <= max_cells
        v[i, :n] = torch.tensor(row[4])
        m[i, :n] = 1
    assert torch.isfinite(v).all() and torch.isfinite(p).all() and torch.isfinite(y).all()
    return p, v, m, y


class QuantileSet(nn.Module):
    def __init__(self):
        super().__init__()
        self.encoder = nn.Sequential(nn.Linear(4, 8), nn.Tanh(), nn.Linear(8, 8), nn.Tanh())
        self.readout = nn.Sequential(nn.Linear(13, 8), nn.Tanh(), nn.Linear(8, 3))

    def forward(self, p, v, m, variant):
        if variant == "value_set":
            v = torch.cat((v[..., :3], torch.zeros_like(v[..., 3:])), dim=-1)
        u = (self.encoder(v) * m).sum(1) / m.sum(1).clamp_min(1)
        if variant == "position_only":
            u = torch.zeros_like(u)
        d = self.readout(torch.cat((p, u), -1))
        med = d[:, 0]
        return torch.stack((med - F.softplus(d[:, 1]), med, med + F.softplus(d[:, 2])), dim=-1)


def scale(x, dim):
    return x.mean(dim), x.std(dim, unbiased=False).clamp_min(.01)


def fit(train, hold, seed, variant):
    tr = [row for rs in train.values() for row in rs]
    p, v, m, y = tensors(tr)
    hp, hv, hm, hy = tensors(hold)
    weight = torch.tensor([1/len(rs) for rs in train.values() for _ in rs])
    weight /= weight.sum()
    pm, ps = scale(p, 0)
    vm, vs = scale(v[..., :3][m.squeeze(-1).bool()], 0)

    def normalize(p, v):
        return (p-pm)/ps, torch.cat(((v[..., :3]-vm)/vs, v[..., 3:]), -1)

    p, v = normalize(p, v)
    hp, hv = normalize(hp, hv)
    torch.manual_seed(seed)
    net = QuantileSet()
    opt = torch.optim.Adam(net.parameters(), lr=.015, weight_decay=.002)
    for _ in range(180):
        opt.zero_grad()
        res = y[:, None] - net(p, v, m, variant)
        loss = (torch.maximum(LEVELS*res, (LEVELS-1)*res).mean(-1)*weight).sum()
        loss.backward()
        opt.step()
    with torch.no_grad():
        pred = net(hp, hv, hm, variant)
        assert (pred[:, 0] <= pred[:, 1]).all() and (pred[:, 1] <= pred[:, 2]).all()
        # Row indices cannot carry time; only the explicit time coordinate can.
        torch.testing.assert_close(pred, net(hp, hv.flip(1), hm.flip(1), variant))
        altered = hv.clone()
        altered[..., 3] *= -1
        changed = (net(hp, altered, hm, variant) - pred).abs().max().item()
        if variant != "relative_time":
            assert changed == 0
        else:
            assert changed > 1e-6
        return pred.numpy(), hy.numpy(), changed


def metrics(q, y):
    lo, med, hi = q.T
    width = hi-lo
    miss = 20*(np.maximum(lo-y, 0) + np.maximum(y-hi, 0))
    return dict(n=len(y), coverage=float(np.mean((lo <= y) & (y <= hi))),
                width_m=float(np.mean(width)), center_mae_m=float(np.mean(np.abs(med-y))),
                interval_score_m=float(np.mean(width+miss)))


def run(raw, repo):
    lock = repo/"results/pedroam_calibration/F134_lock_summary.json"
    if sha(lock) != LOCK:
        raise ValueError("Unexpected F134 source lock")
    pin = json.loads(lock.read_bytes())
    for filename, digest in pin["source_files"].items():
        if sha(raw/filename) != digest:
            raise ValueError(f"Unexpected source file digest: {filename}")
    data = {rig: source_rows(raw, rig) for rig in WALKS}
    assert {rig: len(rs)//4 for rig, rs in data.items()} == pin["fit"]["fit_counts"]
    output = []
    for rig, held in data.items():
        train = {key: rs for key, rs in data.items() if key != rig}
        for seed in SEEDS:
            for variant in VARIANTS:
                q, y, flipped = fit(train, held, seed, variant)
                groups = {}
                for sign in (-1, 1):
                    for arm in ("sync", "shift"):
                        idx = [i for i,row in enumerate(held) if row[1:3] == (sign,arm)]
                        groups[f"{sign}/{arm}"] = metrics(q[idx], y[idx])
                if variant == "position_only":
                    for i in range(0,len(held),4):
                        np.testing.assert_allclose(q[i:i+4],np.broadcast_to(q[i],(4,3)),rtol=0,atol=1e-6)
                output.append(dict(rig=rig, seed=seed, variant=variant,
                                   clock_sign_flip_max_change_m=flipped, groups=groups))
    return dict(scope="development-only: leave one source rig out, no external holdout",
                source_members_verified=len(pin["source_files"]), source_lock_sha256=LOCK,
                python=platform.python_version(), torch=str(torch.__version__), numpy=np.__version__,
                source_windows=pin["fit"]["fit_counts"], parameters=sum(p.numel() for p in QuantileSet().parameters()),
                results=output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    result = run(args.raw, Path(__file__).resolve().parents[2])
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

