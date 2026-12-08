"""Offline neural comparators for the check_quality synthetic substitution test."""
import argparse
import json
from pathlib import Path
import statistics
import tempfile
import time

import torch
from torch import nn
from check_quality import BASES, channel_plate, distance, metrics, plate


def candidates(codes, records):
    """Enumerate the same nearest one-substitution candidates seen by layout."""
    pairs, targets, groups, default = [], [], [], []
    for row, (truth, obs, quality, _) in enumerate(records):
        labels = []
        if obs in codes:
            default.append(codes.index(obs))
        else:
            default.append(-1)
            for label, code in enumerate(codes):
                if distance(code, obs) != 1:
                    continue
                # Reference and observed base, equality, local Phred, read position.
                pairs.append([[int(a == b) for a in BASES] + [int(a == r) for a in BASES]
                              + [float(b == r), q / 40., pos / 7.]
                              for pos, (r, b, q) in enumerate(zip(code, obs, quality))])
                targets.append(float(label == truth))
                labels.append((len(pairs)-1, label))
        if labels:
            groups.append((row, labels))
    return torch.tensor(pairs), torch.tensor(targets), groups, default


class Comparator(nn.Module):
    def __init__(self, steps):
        super().__init__()
        self.steps = steps
        if steps:
            self.embed = nn.Linear(11, 16)
            self.block = nn.TransformerEncoderLayer(16, 2, 32, dropout=0., batch_first=True)
            self.head = nn.Linear(16, 1)
        else:
            self.mlp = nn.Sequential(nn.Flatten(), nn.Linear(88, 32), nn.ReLU(), nn.Linear(32, 1))

    def forward(self, x):
        if not self.steps:
            return self.mlp(x).squeeze(-1)
        hidden = self.embed(x)
        for _ in range(self.steps):
            hidden = self.block(hidden)
        return self.head(hidden.mean(1)).squeeze(-1)


def train(steps, x, y):
    torch.manual_seed(233)
    model = Comparator(steps)
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.002)
    loss = nn.BCEWithLogitsLoss()
    for _ in range(10):
        for ids in torch.randperm(len(x)).split(256):
            optimizer.zero_grad()
            loss(model(x[ids]), y[ids]).backward()
            optimizer.step()
    return model.eval()


@torch.inference_mode()
def logits(model, features):
    return torch.cat([model(batch) for batch in features.split(512)]).tolist()


def predictions(groups, default, scores, cutoff):
    pred = default.copy()
    for i, group in groups:
        ordered = sorted(((scores[j], label) for j, label in group), reverse=True)
        best, label = ordered[0]
        rival = ordered[1][0] if len(ordered) > 1 else float("-inf")
        if best >= cutoff and best - rival >= cutoff and best > rival:
            pred[i] = label
    return pred


def evaluate(records, groups, default, scores, cutoff):
    return metrics(records, predictions(groups, default, scores, cutoff))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=args.output))
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    training = [candidates(*plate(seed, 5000)) for seed in (607, 1009, 2029)]
    x, y = (torch.cat([data[i] for data in training]) for i in (0, 1))
    v_codes, val = plate(12713, 12000)
    t_codes, test = plate(54037, 12000)
    vx, _, vg, vd = candidates(v_codes, val)
    tx, _, tg, td = candidates(t_codes, test)
    flat = [(lab,seq,(40,)*len(q),kind) for lab,seq,q,kind in test]
    fx, _, fg, fd = candidates(t_codes, flat)
    c_codes, challenge = channel_plate(80123,12000)
    cx, _, cg, cd = candidates(c_codes,challenge)
    results = {}
    for name, steps in [("mlp", 0), ("transformer_1", 1), ("transformer_3_shared", 3)]:
        model = train(steps, x, y)
        vs = logits(model, vx)
        choices = []
        # A cutoff above the observed logits can reproduce exact-only assignment.
        for cutoff in [0, .5, 1, 2, 3, 4, 5, 6, 8, 12, 20, 1000]:
            m = evaluate(val, vg, vd, vs, cutoff)
            if m["false_accept"] <= .01*m["unknown"]:
                choices.append((m["correct_trimmed"], -m["false_accept"], cutoff))
        cutoff = max(choices)[2]
        torch.save({"steps":steps, "cutoff":cutoff, "weights":model.state_dict()},
                   root/f"{name}.pt")
        times = []
        for _ in range(5):
            start = time.perf_counter()
            scores = logits(model, tx)
            times.append(time.perf_counter() - start)
        results[name] = {"parameters":sum(p.numel() for p in model.parameters()),
                         "validation_cutoff":cutoff, "holdout":evaluate(test, tg, td, scores, cutoff),
                         "flat_quality":evaluate(flat, fg, fd, logits(model, fx), cutoff),
                         "phred_channel":evaluate(challenge,cg,cd,logits(model,cx),cutoff),
                         "scored_candidate_pairs":len(tx), "forward_median_seconds":statistics.median(times)}
    out = root / "neural.json"
    out.write_text(json.dumps(results,indent=2))
    print(out)
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    main()
