"""Train a neural reviewer offline and compile its high-confidence decisions for Rust lookup."""

import argparse, collections, itertools, os
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

parser = argparse.ArgumentParser(
    description="Compile a small neural barcode reviewer for an 8 nt sample panel."
)
for key in ("controls", "aliases", "background", "out"):
    parser.add_argument("--" + key, type=Path, required=True)
args = parser.parse_args()


def lines(p):
    return [line.split("\t") for line in p.read_text(encoding="utf8").splitlines()]


header, *panel = lines(args.aliases)
bg_header, *bg = lines(args.background)
if (
    len(header) != 2
    or header[0] != "segpe-barcode-aliases-v1"
    or len(bg_header) != 2
    or bg_header[0]
    not in ("segpe-barcode-background-v1", "segpe-barcode-background-v2")
    or header[1] != bg_header[1]
):
    parser.error("incompatible alias and background headers")
if any(
    len(row) != 3
    or row[0] not in ("barcode", "alias")
    or not row[1]
    or len(row[2]) != 8
    or set(row[2]) - set("ACGT")
    for row in panel
):
    parser.error("invalid eight-base sample or alias")
if len(set(row[2] for row in panel)) != len(panel):
    parser.error("duplicate barcode or alias")
if any(len(row) != 4 or row[0] not in ("unknown", "sample") for row in bg):
    parser.error("invalid background row")
native = {s: q for kind, s, q in panel if kind == "barcode"}
labels = np.array(sorted(native))
lid = {s: i for i, s in enumerate(labels)}
alphabet = "ACGT"
if len(labels) < 3 or any(len(q) != 8 for _, _, q in panel):
    parser.error("requires >=3 samples with 8 nt barcodes")
refs = np.array([[alphabet.index(v) for v in q] for _, _, q in panel])
if any(s not in native for _, s, _ in panel) or len(native) != sum(
    kind == "barcode" for kind, s, q in panel
):
    parser.error("each sample needs one canonical barcode")
ref_sample = np.array([lid[s] for _, s, _ in panel])
canon = np.array(
    [
        next(i for i, (kind, n, _) in enumerate(panel) if kind == "barcode" and n == s)
        for s in labels
    ]
)
neg = {q: float(n) for kind, _, q, n in bg if kind == "unknown"}
counts = {q: float(n) for kind, _, q, n in bg if kind == "sample"}
if (
    set((s, q) for _, s, q in panel)
    != set((s, q) for kind, s, q, n in bg if kind == "sample")
    or not neg
    or not all(np.isfinite(n) and n > 0 for n in [*neg.values(), *counts.values()])
):
    parser.error(
        "background references must match the panel and have finite positive counts"
    )
prior = np.log(np.array([counts[q] for _, _, q in panel]))


def features(rows):
    allx = []
    alli = []
    for start in range(0, len(rows), 1024):
        rr = rows[start : start + 1024]
        n = len(rr)
        r = np.arange(n)[:, None]
        seq = np.array([[alphabet.index(c) for c in s] for _, s, _ in rr])
        q = np.array([[ord(c) - 33 for c in qq] for _, _, qq in rr])
        dif = seq[:, None, :] != refs
        err = np.minimum(0.75, 10.0 ** (-q / 10))
        odds = np.log(err / (3 * (1 - err)))
        ll = prior + (dif * odds[:, None, :]).sum(2)
        # Pool haplotypes by sample before shortlisting the top two identities.
        mixture = np.zeros((n, len(labels)))
        for j, s in enumerate(ref_sample):
            mixture[:, s] += np.exp(ll[:, j])
        top = np.argsort(-mixture, axis=1, kind="stable")[:, :3]
        ids = top[:, :2]

        def rep(v):
            return np.broadcast_to(v[:, None], (n, 2))

        lp = np.log(mixture[r, ids])
        runner = np.log(mixture[r, ids[:, ::-1]])
        best = np.stack(
            [
                np.where(ref_sample == ids[:, i, None], ll, -np.inf).argmax(1)
                for i in range(2)
            ],
            axis=1,
        )
        ds = dif[r, best]
        dc = dif[r, canon[ids]]
        qmis = np.where(ds, q[:, None, :], 99).min(2)
        x = [
            lp,
            lp - runner,
            lp - np.log(mixture[r, top[:, 2:3]]),
            ds.sum(2),
            dc.sum(2),
            qmis,
            rep(q.mean(1)),
            rep(q.min(1)),
            rep(np.log1p([neg.get(s, 0.0) for _, s, _ in rr])),
            rep((dif.sum(2) == 1).sum(1)),
            prior[best],
        ]
        for k in range(8):
            x.append(ds[:, :, k] * (1 + q[:, k, None]))
        allx.append(np.stack(x, axis=-1).reshape(n * 2, -1))
        alli.append(ids)
    return np.concatenate(allx), np.concatenate(alli)


def augment(rows, seed):
    rng = np.random.default_rng(seed)
    q = np.array([[ord(c) - 33 for c in qq] for _, _, qq in rows])
    known = np.array([s != "UNKNOWN" for s, _, _ in rows])
    ep = 10.0 ** (-q / 10)
    ans = []
    for rate in [0.01, 0.05]:
        lo, hi = 0.0, 100000.0
        for _ in range(40):
            mid = (lo + hi) / 2
            if np.minimum(1, ep[known] * mid).mean() < rate:
                lo = mid
            else:
                hi = mid
        for (s, seq, qq), prob in zip(rows, np.minimum(1, ep * hi)):
            if s == "UNKNOWN":
                continue
            code = list(native[s])
            for k in np.flatnonzero(rng.random(8) < prob):
                code[k] = rng.choice(list(alphabet.replace(code[k], "")))
            ans.append((s, "".join(code), qq))
        ans.extend(x for x in rows if x[0] == "UNKNOWN")
    return list(rows) + ans


def classify(model, features):
    xx, ids = features
    pp = model.predict_proba(xx)[:, 1].reshape(-1, 2)
    idx = pp.argmax(1)
    v = pp.max(1)
    v[pp[:, 0] == pp[:, 1]] = -np.inf
    return labels[ids[np.arange(len(ids)), idx]], v


def mask(q):
    return sum(1 << i for i, v in enumerate(q) if ord(v) - 33 <= 20)


rows = lines(args.controls)
if any(len(r) != 3 for r in rows):
    parser.error("expected three columns in the training controls")
if any(
    s not in native
    and s != "UNKNOWN"
    or len(seq) != 8
    or set(seq) - set(alphabet)
    or len(q) != 8
    or any(not 33 <= ord(c) <= 126 for c in q)
    for s, seq, q in rows
):
    parser.error("invalid labelled training observation")
if not any(s == "UNKNOWN" for s, _, _ in rows) or not any(
    s != "UNKNOWN" for s, _, _ in rows
):
    parser.error("training needs known and unknown observations")
train = augment(rows, 5421)
tx, idx = features(train)
target = (idx == np.array([lid.get(s, -1) for s, _, _ in train])[:, None]).ravel()
model = make_pipeline(
    StandardScaler(),
    MLPClassifier(
        hidden_layer_sizes=(24, 12),
        max_iter=35,
        batch_size=512,
        random_state=21,
        early_stopping=True,
    ),
)
with threadpool_limits(limits=1):
    model.fit(tx, target)

# Compile nearby words that are absent from the panel; exact observations always use stage one.
words = set()
for seq in native.values():
    for n in (1, 2):
        for pos in itertools.combinations(range(8), n):
            for changes in itertools.product(
                *(alphabet.replace(seq[i], "") for i in pos)
            ):
                w = list(seq)
                for i, c in zip(pos, changes):
                    w[i] = c
                words.add("".join(w))
words = sorted(words - {q for _, _, q in panel})
profiles = collections.defaultdict(list)
for _, _, q in rows:
    bits = mask(q)
    if bits:
        profiles[bits].append([ord(c) for c in q])
profiles = sorted(profiles.items(), key=lambda item: (-len(item[1]), item[0]))[:16]
with (
    args.out.open("x", encoding="utf8", newline="\n") as out,
    threadpool_limits(limits=1),
):
    print("segpe-r1-review-v1", header[1], sep="\t", file=out)
    for row in panel:
        print(*row, sep="\t", file=out)
    for bits, observations in profiles:
        q = "".join(chr(int(v)) for v in np.median(observations, axis=0))
        print("mask", bits, sep="\t", file=out)
        winner, score = classify(model, features([(".", seq, q) for seq in words]))
        for seq, name, prob in zip(words, winner, score):
            if prob >= 0.9:
                print("score", bits, seq, name, repr(float(prob)), sep="\t", file=out)
