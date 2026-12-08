import tempfile
import unittest
from pathlib import Path
from check_trim_truth import audit


class AuditTest(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory(); self.addCleanup(temp.cleanup)
        self.truth=Path(temp.name)/'truth.tsv'; self.out=Path(temp.name)/'accepted.fq'
        self.truth.write_text('read_id\tdecision\tadapter\traw\traw_quality\tpayload\n'+''.join(f'r{i}\t{d}\t{a}\tACGT\tIJKL\t{p}\n' for i,(d,a,p) in enumerate([('accept','artificial','AC'),('accept','absent','ACGT'),('reject','absent','-')])))

    def score(self, rows):
        self.out.write_text(''.join(f'@{i}\n{s}\n+\n{q}\n' for i,s,q in rows)); return audit(self.truth,[self.out])['counts']

    def test_perfect(self):
        c=self.score([('r1','ACGT','IJKL'),('r0','AC','IJ')]); self.assertEqual((c['exact'],c['correct_reject']),(2,1))

    def test_distinct_failures(self):
        c=self.score([('r0','ACG','IJK'),('r1','A','I'),('r2','ACGT','IJKL')]); self.assertEqual([c[k] for k in ('undertrim','overtrim','false_accept','exact')],[1,1,1,0])
        c=self.score([('r0','AT','IJ')]); self.assertEqual((c['wrong_sequence'],c['missing']),(1,1))
        self.assertEqual(self.score([('r0','AC','II')])['wrong_quality'],1)

    def test_invalid_records(self):
        for rows in [[('r0','AC','IJ')]*2,[('extra','AC','IJ')],[('r0','AC','I')]]:
            with self.assertRaises(ValueError): self.score(rows)
        self.truth.write_text(self.truth.read_text()+self.truth.read_text().splitlines(True)[1]);
        with self.assertRaises(ValueError): self.score([])


if __name__=='__main__': unittest.main()
