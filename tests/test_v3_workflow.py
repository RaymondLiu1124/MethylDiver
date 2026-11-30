"""Run the v3 worked promoter and an independent 2-by-3 fit through the CLI."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam
from test_modbam import make_read


class TestV3Workflow(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.seq = "AACG"*32
        self.ref = self.root/"hg.fa"
        self.ref.write_text(">chrToy\n"+self.seq+"\n")
        pysam.faidx(str(self.ref))
        self.bed = self.root/"regions.bed"
        self.bed.write_text("chrToy\t0\t128\tpromoter\n")
        self.zero, self.one = "0"*32, "1"*32
        self.a = self.bam("A", [(self.zero,24),(self.one,6)])
        self.b = self.bam("B", [(self.zero,6),(self.one,24)])

    def bam(self,name,groups):
        header = {"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[{"SN":"chrToy","LN":128}]}
        path = self.root/(name+".bam")
        with pysam.AlignmentFile(path,"wb",header=header) as out:
            for i,(pattern,n) in enumerate(groups):
                for j in range(n):
                    out.write(make_read(f"{name}-{i}-{j}",pattern,sequence=self.seq,header=header))
        pysam.index(str(path))
        return path

    def cli(self, *args, fail=False):
        run = subprocess.run([sys.executable,"-m","methyldiver",*map(str,args)],
                             cwd=self.root,text=True,capture_output=True)
        self.assertEqual(run.returncode,2 if fail else 0,run.stderr)
        return run

    def table(self,path):
        fn = gzip.open if path.endswith(".gz") else open
        with fn(self.root/path,"rt") as stream:
            return list(csv.DictReader(stream,delimiter="\t"))

    def test_worked_example(self):
        for label, bam in (("A",self.a),("B",self.b)):
            self.cli("stats","--input",bam,"--reference",self.ref,"--regions-bed",self.bed,
                     "--output",label,"--patterns","000,111")
        rows = self.table("A/units.tsv.gz")
        self.assertEqual(len(rows),30)
        self.assertEqual((rows[0]["complete_depth"],rows[0]["n_000"],rows[0]["n_111"]),("30","24","6"))
        self.assertAlmostEqual(float(rows[0]["beta"]),0.2)
        self.assertAlmostEqual(float(rows[0]["entropy"]),0.241,places=3)
        self.assertEqual(self.table("A/ranked_patterns.tsv")[0]["median_min_frequency"],"0.2")
        self.cli("discover","--control","A","--test","B/units.tsv.gz","--regions-bed",self.bed,"--output","diff")
        rank, = self.table("diff/ranked_regions.tsv")
        self.assertEqual(rank["n_units"],"30")
        self.assertAlmostEqual(float(rank["median_ed"]),0.527325,places=5)
        self.assertAlmostEqual(float(rank["mean_delta_entropy"]),0)
        self.assertAlmostEqual(float(rank["mean_delta_beta"]),0.6)
        self.cli("cluster","fit","--input",self.a,"--regions-bed","diff/top_regions.bed","--reference",self.ref,"--output","fit")
        region, = self.table("fit/region_ed.tsv")
        self.assertEqual((region["reads_a"],region["reads_b"],region["n_eligible_units"],region["median_ed"]),("24","6","30","1.0"))
        self.assertEqual(len(self.table("fit/unit_ed.tsv.gz")),30)
        top = self.table("fit/top_units.tsv")
        self.assertEqual(len(top),10)
        self.assertEqual([int(row["start"]) for row in top],list(range(2,42,4)))
        self.cli("cluster","apply","--input",self.b,"--reference",self.ref,"--model","fit/model.json","--output","apply")
        self.assertEqual(self.table("apply/region_ed.tsv")[0]["median_ed"],"1.0")
        self.cli("discover","--control","B","--test","A","--min-depth","31","--output","zero")
        self.assertEqual(self.table("zero/ranked_regions.tsv"),[])
        self.assertEqual(self.table("zero/three_metrics.tsv"),[])

    def test_independent_fits_and_swap(self):
        third = self.bam("C", [(self.one,10),(self.zero,10),("01"*16,10)])
        self.cli("cluster","compare","--control",self.a,"--test",third,"--reference",self.ref,"--output","fixed")
        for sample in ("control","test"):
            model = json.loads((self.root/"fixed"/sample/"model.json").read_text())
            self.assertEqual(model["clusters"], 2)
            self.assertFalse((self.root/"fixed"/sample/"cluster_selection.tsv").exists())
        self.assertEqual(len(self.table("fixed/cluster_comparisons.tsv")), 4)
        for a,b,dest in ((self.a,third,"ac"),(third,self.a,"ca")):
            self.cli("cluster","compare","--control",a,"--test",b,"--reference",self.ref,"--output",dest,"--clusters","auto")
        def matrix(path):
            return {(r["cluster_a"],r["cluster_b"]):float(r["median_ed"])
                    for r in self.table(path+"/cluster_comparisons.tsv")}
        forward, reverse = matrix("ac"), matrix("ca")
        self.assertEqual(len(forward),6)
        self.assertEqual(forward,{(b,a):v for (a,b),v in reverse.items()})
        self.assertEqual(set(forward.values()),{0.0,1.0})

    def test_missing_cpg_does_not_bridge_units(self):
        from methyldiver.cluster_ed import counts_by_region
        partial = self.bam("gaps",[(self.zero,6),(self.one,6)])
        self.cli("cluster","fit","--input",partial,"--reference",self.ref,"--output","fit")
        source = self.root/"fit/assignments.tsv"
        with source.open() as handle:
            rows = list(csv.DictReader(handle,delimiter="\t"))
        for row in rows:
            sites = row["cpg_anchors"].split(",")
            row["cpg_anchors"] = ",".join(sites[:1]+sites[2:])
            row["calls"] = row["calls"][:1]+row["calls"][2:]
        with source.open("w") as handle:
            writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        counts, = counts_by_region(source.parent,source.parent/"model.json",self.ref)
        for units in counts.triplets.values():
            self.assertEqual(len(units),28)
            self.assertNotIn((2,10,14),units)

    def test_parallel_stats_preserve_boundary_units(self):
        # Force two jobs by placing CpGs in widely separated segments.
        sequence = self.seq + "A"*100001 + self.seq
        ref = self.root/"long.fa"
        ref.write_text(">chrToy\n"+sequence+"\n")
        pysam.faidx(str(ref))
        header = {"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[{"SN":"chrToy","LN":len(sequence)}]}
        bam = self.root/"long.bam"
        with pysam.AlignmentFile(bam,"wb",header=header) as handle:
            for start in (0,len(sequence)-len(self.seq)):
                for i in range(5):
                    handle.write(make_read(f"{start}-{i}",self.one,sequence=self.seq,header=header,start=start))
        pysam.index(str(bam))
        for workers in ("1","2"):
            self.cli("stats","--input",bam,"--reference",ref,"--threads",workers,"--output","jobs"+workers)
        rows = self.table("jobs2/units.tsv.gz")
        self.assertEqual(len(rows),60)
        self.assertEqual(rows,self.table("jobs1/units.tsv.gz"))
        self.assertEqual(len({r["cpg_anchors"] for r in rows}),60)
        # Table intersections use coordinates irrespective of the name of the selected BED region.
        self.cli("stats","--input",bam,"--reference",ref,"--region","chrToy:0-128","--output","subset")
        self.cli("discover","--control","jobs1","--test","subset","--output","intersection")
        shared = self.table("intersection/three_metrics.tsv")
        self.assertEqual(len(shared),30)
        self.assertTrue(all(float(r["epiallele_distance"]) == 0 for r in shared))

    def test_incompatible_unit_sizes(self):
        args = ["--input",self.a,"--reference",self.ref,"--regions-bed",self.bed]
        self.cli("stats",*args,"--output","three")
        self.cli("stats",*args,"--N","4","--output","four")
        self.cli("discover","--control","three","--test","four","--output","bad",fail=True)
        self.assertFalse((self.root/"bad").exists())
