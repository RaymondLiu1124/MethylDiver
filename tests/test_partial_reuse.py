import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam

from methyldiver.partial_reuse import DEFAULTS, consensus, decide
from test_modbam import make_read


class TestDecisions(unittest.TestCase):
    def test_exact_flank_conflict_and_abstentions(self):
        centers = ["0000011111","0000000000"]
        cfg = dict(DEFAULTS,mode="flank")
        states = {40:[1,0],70:[1,0]}
        for calls,flank,mode,reason,cluster,method in [
            ("0000......",{},"regional","multiple_compatible_clusters","unassigned",""),
            ("......0000",{},"flank","","C2","partial_unique_exact"),
            ("0000......",{40:1,70:1},"flank","","C1","partial_flank_supported"),
            ("0000......",{40:1,70:0},"flank","inconclusive_flank","unassigned",""),
            ("......0000",{40:1,70:1},"flank","conflicting_evidence","unassigned",""),
            ("1000......",{40:1,70:1},"flank","no_compatible_cluster","unassigned",""),
            ("..........",{40:1,70:1},"flank","no_observed_regional_cpgs","unassigned",""),
            ("..0......1",{},"regional","too_few_observed_regional_cpgs","unassigned","")]:
            with self.subTest(calls=calls,flank=flank,mode=mode):
                d = decide(calls,centers,flank,states,dict(cfg,mode=mode))
                self.assertEqual((d.reason,d.cluster,d.method),(reason,cluster,method))
        d = decide("0000......",centers,{40:1,70:1},{40:[1,None],70:[1,None]},cfg)
        self.assertEqual(d.reason,"insufficient_informative_overlap")
        self.assertEqual(decide(".0.0.1....",centers[:1],{},states,cfg).reason,"single_cluster_uninformative")
        self.assertEqual(decide(".0.0.1....",[],{},states,cfg).reason,"no_model")
        self.assertEqual(decide(".1.0.1.",["0100011","1100001"],{}, {},cfg).cluster,"C1")

    def test_pairwise_three_clusters_and_consensus_boundaries(self):
        cfg = dict(DEFAULTS,mode="flank")
        self.assertEqual(consensus(1,4,cfg),1)
        self.assertIsNone(consensus(0,4,cfg))
        self.assertIsNone(consensus(2,4,cfg))
        cs = ["00000","00001","00010"]
        states = {10:[0,1,None],20:[0,1,None],30:[0,None,1],40:[0,None,1]}
        d = decide("000..",cs,{10:0,20:0},states,cfg)
        self.assertEqual(d.reason,"insufficient_informative_overlap")
        d = decide("000..",cs,dict.fromkeys(states,0),states,cfg)
        self.assertEqual((d.cluster,d.method,d.audit()[3]),("C1","partial_flank_supported",4))
        states = {10:[0,1,1],20:[0,1,1]}
        d = decide("000..",cs,{10:0,20:0},states,cfg)
        self.assertEqual((d.cluster,d.audit()[3]),("C1",2))
        # An excluded cluster must beat every compatible one to veto the region.
        three = ["0000","0001","1111"]
        cfg = dict(cfg,min_observed_cpgs=2)
        unanimous = {10:[0,0,1],20:[0,0,1]}
        self.assertEqual(decide("00..",three,{10:1,20:1},unanimous,cfg).reason,"conflicting_evidence")
        unknown = {10:[0,None,1],20:[0,None,1]}
        self.assertEqual(decide("00..",three,{10:1,20:1},unknown,cfg).reason,"insufficient_informative_overlap")


class TestReuseCLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.seq = "AACG"*16
        self.header = {"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[{"SN":"toy","LN":len(self.seq)}]}
        self.ref = self.root/"ref.fa"
        self.ref.write_text(">toy\n"+self.seq+"\n")
        pysam.faidx(str(self.ref))
        # BED boundaries split the CpGs at 10 and 54; anchors 14..50 are inside.
        self.bed = self.root/"target.bed"
        self.bed.write_text("toy\t11\t55\tgate\n")

    def bam(self,name,records):
        path = self.root/(name+".bam")
        with pysam.AlignmentFile(str(path),"wb",header=self.header) as out:
            for q,rg,regional,flank,reverse in records:
                vector = flank*3 + regional + flank*3
                tagged = vector[::-1] if reverse else vector
                r = make_read(q,"0"*16,sequence=self.seq,header=self.header,reverse=reverse,
                              ml=[{"1":255,"0":0,".":127}[v] for v in tagged])
                r.set_tag("RG",rg)
                out.write(r)
        pysam.index(str(path))
        return path

    def cli(self, mode, bam, dest, *options, fail=False, ref=None):
        args = ["--regions-bed",self.bed] if mode=="fit" else []
        run = subprocess.run([sys.executable,"-m","methyldiver","cluster",mode,"--input",bam,
            "--reference",ref or self.ref,"--output",self.root/dest,*args,*options],
            capture_output=True,text=True)
        self.assertEqual(run.returncode,2 if fail else 0,run.stderr)
        if fail: self.assertFalse((self.root/dest).exists())
        return run

    def rows(self,dest,name="assignments"):
        with (self.root/dest/(name+".tsv")).open() as src:
            return list(csv.DictReader(src,delimiter="\t"))

    def test_freeze_apply_and_accounting(self):
        a,b = "0000000000","0000011111"
        # The same QNAME in distinct RGs is two molecules. Each cluster has 5 linked reads.
        complete = [(str(i),rg,p,f,i%2==1) for rg,p,f in [("a",a,"0"),("b",b,"1")] for i in range(5)]
        partials = [(f"p{i}","a","0000......","1",False) for i in range(15)]
        train = self.bam("train",complete+partials)
        for dest,options in [("regional",["--region-only"]),("off",["--region-only","--partial-reuse","off"]),
                             ("flank",["--partial-reuse","flank","--clusters","auto","--max-clusters","3"])]:
            self.cli("fit",train,dest,*options)
        for name in ["assignments.tsv","regions.tsv","patterns.tsv","model.json"]:
            self.assertEqual((self.root/"regional"/name).read_bytes(),(self.root/"off"/name).read_bytes())
        self.assertEqual(self.rows("flank","patterns"),self.rows("regional","patterns"))
        clean = self.bam("clean",complete)
        self.cli("fit",clean,"clean_fit","--sample-label","train","--partial-reuse","flank","--clusters","auto","--max-clusters","3")
        clean_model = json.loads((self.root/"clean_fit/model.json").read_text())
        self.assertEqual(self.rows("clean_fit","patterns"),self.rows("flank","patterns"))
        path = self.root/"flank/model.json"
        region = json.loads(path.read_text())["regions"][0]
        self.assertEqual(region,clean_model["regions"][0])
        self.assertEqual(region["medoids"],[a,b])
        self.assertEqual(region["cpg_anchors"],list(range(14,51,4)))
        self.assertEqual([d["anchor"] for d in region["flank_profiles"]],[2,6,58,62])
        for profile in region["flank_profiles"]:
            self.assertEqual(profile["clusters"],[[5,0,0],[0,5,1]])
        held = self.bam("held",[("1","test","0000......","1",True),("2","test","......0000","1",False),
            ("3","test",a,"1",False),("4","test","..........","1",False)])
        self.cli("apply",held,"out","--model",path)
        rows = self.rows("out")
        self.assertEqual([(r["cluster"],r["assignment_method"],r["reason"]) for r in rows],[
            ("C2","partial_flank_supported",""),("unassigned","","conflicting_evidence"),
            ("C1","complete_nearest",""),("unassigned","","no_observed_regional_cpgs")])
        self.assertEqual([rows[0][key] for key in ("calls","distance_C1","margin","informative_flank_sites",
                         "exact_candidate_ids")],["0000......","","","4","C1,C2"])
        summary, = self.rows("out","regions")
        self.assertEqual([int(summary[k]) for k in ("eligible","complete","partial","all_missing","assigned_denominator",
                         "complete_assigned_denominator","unassigned","partial_flank_supported_C2")],[4,1,2,1,2,1,2,1])
        changed = self.root/"changed.fa"
        changed.write_text(">toy\nT"+self.seq[1:]+"\n")
        pysam.faidx(str(changed))
        self.assertIn("flank reference mismatch",self.cli("apply",held,"bad","--model",path,fail=True,ref=changed).stderr)
        self.cli("fit",train,"invalid","--partial-reuse","regional","--full-read",fail=True)
