"""Audit one end of an ordinary 3-prime trimming run (no merging or reorientation).

Ordered TSV columns: read_id, decision, adapter, raw, raw_quality, payload.
Use accept/reject and absent/native/artificial; for reject use - as payload.
For accepted reads payload must be the independently expected retained prefix.
Use one invocation per mate; IDs are first FASTQ tokens without the @ sign.
Supply ONLY accepted-output FASTQ bins, including the unclassified bin if it
represents retained reads in trim-only mode. Omitted positives count as missing.
Use --source native-independent only for externally established boundaries and
negative labels, not labels derived from the caller. Plain or gzip inputs.
"""
import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path


def op(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='ascii', newline='')


def records(path):
    with op(path) as f:
        while (h := f.readline()):
            s, plus, q = (f.readline() for _ in range(3))
            s, q = s.rstrip('\r\n'), q.rstrip('\r\n')
            if not h.startswith('@') or not h[1:].split() or not plus.startswith('+') or not q or len(s) != len(q) or any(not 33 <= ord(c) <= 126 for c in q):
                raise ValueError(f'malformed FASTQ in {path}')
            yield h[1:].split()[0], s, q


def audit(truth, outputs):
    pending = {}
    counts = Counter(dict.fromkeys(('accepted_truth','rejected_truth','exact','overtrim','undertrim','wrong_sequence','wrong_quality','missing','false_accept','correct_reject'), 0))
    strata = {}
    with op(truth) as f:
        rows = csv.DictReader(f, delimiter='\t')
        if rows.fieldnames != 'read_id decision adapter raw raw_quality payload'.split():
            raise ValueError('invalid TSV header')
        for r in rows:
            k, d, a, s, q, p = (r[c] for c in rows.fieldnames)
            if None in r or not k or k.split() != [k] or k in pending or d not in ('accept','reject') or a not in ('absent','native','artificial') or not s or set(s)-set('ACGTN') or not q or len(q)!=len(s) or any(not 33<=ord(c)<=126 for c in q):
                raise ValueError(f'invalid or duplicate truth row {rows.line_num}')
            if (d=='reject' and p!='-') or (d=='accept' and (not p or not s.startswith(p) or ((p==s)!=(a=='absent')))):
                raise ValueError(f'inconsistent expected decision/boundary at {rows.line_num}')
            pending[k] = d,a,s,q,p
            counts['accepted_truth' if d=='accept' else 'rejected_truth'] += 1
            strata.setdefault(a, Counter())
    if not pending:
        raise ValueError('empty truth')
    def tally(a, key):
        counts[key] += 1
        strata[a][key] += 1
    for path in outputs:
        for k, out, qual in records(path):
            if k not in pending:
                raise ValueError(f'unknown or duplicate output ID: {k}')
            d,a,s,q,p = pending.pop(k)
            if d=='reject': key='false_accept'
            elif not s.startswith(out): key='wrong_sequence'
            elif len(out)<len(p): key='overtrim'
            elif len(out)>len(p): key='undertrim'
            elif qual!=q[:len(p)]: key='wrong_quality'
            else: key='exact'
            tally(a,key)
    for d,a,*_ in pending.values(): tally(a,'missing' if d=='accept' else 'correct_reject')
    return {'counts':dict(counts),'by_adapter':{a:dict(v) for a,v in strata.items()}}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('truth',type=Path)
    parser.add_argument('outputs',type=Path,nargs='+')
    parser.add_argument('--source',choices=('synthetic','native-independent','native-derived'),required=True)
    args=parser.parse_args()
    print(json.dumps(dict(source=args.source,**audit(args.truth,args.outputs)),indent=2))
