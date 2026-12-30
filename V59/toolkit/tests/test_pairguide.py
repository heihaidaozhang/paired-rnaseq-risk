import csv
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from pairguide.core import (allocations,calibrate,choose,evaluate,losses,support)
from pairguide.__main__ import external

ROOT=Path(__file__).resolve().parents[1]
EX=ROOT/"example"


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


class Checks(unittest.TestCase):
    def test_exact_losses(self):
        p=np.array([[.8,.4],[.1,.4]])
        np.testing.assert_allclose(losses(p,[1,0]),[[.025,.05],[.26,.1]])
        self.assertEqual(choose(np.array([.1,.1,.2])),0)

    def test_support_exhaustive(self):
        p=np.array([[.8,.4,.3],[.1,.4,.5],[.9,.2,.6],[.5,.5,.4]])
        all_loss=np.array([losses(p,y) for y in itertools.product([0,1],repeat=len(p))])
        for i in range(3):
            for k,metric in enumerate(("brier","rate")):
                values=all_loss[:,i,None,k]-all_loss[:,:,k]
                np.testing.assert_allclose(support(p,i,metric),[values.min(),values.max()],atol=1e-15)

    def test_disjoint_and_nested(self):
        jobs,runs=allocations(15,[4,8],[0,4,6],10,54,True)
        panels=list(map(set,jobs.keys()))
        self.assertEqual(len(runs),24)
        for draw,pos,t,g in runs:
            self.assertTrue(panels[t[4]] < panels[t[8]])
            self.assertTrue(panels[g[4]] < panels[g[6]])
            self.assertTrue(panels[t[8]].isdisjoint(panels[g[6]]))
        self.assertEqual((jobs,runs),allocations(15,[4,8],[0,4,6],10,54,True))
        with self.assertRaises(ValueError):
            allocations(13,[4,8],[0,6],1,42,False)

    def test_external_only(self):
        with self.assertRaises(ValueError):
            external(EX/"development.csv",["Local","Context"],"DEVA")
        data=external(EX/"development.csv",["Local","Context"],"Test")
        p=np.array([[.1,.9],[.2,.8]])
        a=calibrate(data,[4,8],p,None)
        b=calibrate(data,[4,8],1-p,None)
        self.assertEqual(a[1:],b[1:])
        self.assertFalse(np.allclose(a[0][4],b[0][4]))
        with self.assertRaises(ValueError):
            calibrate(data,[6],p,None)
        with self.assertRaises(ValueError):
            calibrate({},[4],p,None)

    def test_degenerate_calibration_labels(self):
        p=np.array([[.2,.3],[.9,.7]])
        d={4:{"dev1":[(p,[0,0])],"dev2":[(p,[1,0])]}}
        with self.assertRaises(ValueError):
            calibrate(d,[4],p,None)

    def test_zero_call_baseline(self):
        p=np.array([[.2,.8],[.1,.6]])
        probs,default,_=calibrate({},[4,8],p,1)
        jobs,runs=allocations(12,[4,8],[0,4],4,91,False)
        scored=evaluate(["L","H"],p,probs,default,[np.zeros(2)]*len(jobs),
                        runs,[4,8],[0,4],[.001,.002],.05)
        for row in scored["summary"]:
            if row["guide"]:
                self.assertGreater(row["mean_gain"],0)
                self.assertEqual(row["mean_gain_vs_low_rate"],0.)
                self.assertEqual(row["mean_regret"],0.)
                self.assertEqual(row["calls_zero"],4)

    @unittest.skipUnless(shutil.which("Rscript"),"requires Rscript with edgeR")
    def test_real_edgeR(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
            out=Path(tmp)/"run"
            cmd=[sys.executable,"-B","-m","pairguide","--study","Demo","--out",str(out),
                 "--sizes","4,8","--guides","4","--seed","59001","--draws","3","--influence"]
            for key in ("pairs","counts","forecasts","development"):
                cmd.extend(["--"+key,str(EX/(key+".csv"))])
            subprocess.run(cmd,cwd=ROOT,check=True)
            meta=json.loads((out/"run.json").read_text())
            self.assertEqual(meta["people"],15)
            self.assertEqual(meta["scored_genes"],90)
            self.assertEqual(meta["panel_fits"],25)
            self.assertEqual(len(read(out/"influence.csv")),96)
            self.assertEqual(len(read(out/"calibration.csv")),4)
            summary=read(out/"summary.csv")
            self.assertEqual(len(summary),8)
            for r in summary:
                self.assertLessEqual(float(r["mc_net_low"]),float(r["net"])+1e-12)
                self.assertGreaterEqual(float(r["mc_net_high"]),float(r["net"])-1e-12)
            z=read(out/"scores.csv")
            self.assertEqual(len(z),24)
            self.assertTrue(all(0<int(r["calls"])<90 for r in z))
            self.assertNotEqual(subprocess.run(cmd,cwd=ROOT,stderr=subprocess.PIPE).returncode,0)


if __name__=="__main__":
    unittest.main()

