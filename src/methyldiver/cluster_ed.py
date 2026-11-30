"""Epiallele distances on consecutive in-region triplets of assigned molecules."""
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from dataclasses import dataclass
from itertools import groupby, product
from statistics import median
import sys

import pysam

from .coordinates import cpg_positions
from .modbam import Region
from .metrics import compare_counts
from .tables import tsv_output


@dataclass
class ClusterCounts:
    region: Region
    sizes: Counter
    triplets: dict
    min_support: int

    def supported(self):
        return sorted((c for c in self.sizes if self.sizes[c] >= self.min_support),
                      key=lambda c: (-self.sizes[c], int(c[1:])))


def counts_by_region(directory, model_path, reference):
    from .cluster import load_model
    model, loci, _ = load_model(model_path)
    csv.field_size_limit(sys.maxsize)
    with pysam.FastaFile(str(reference)) as fasta, (directory/"assignments.tsv").open() as handle:
        groups = groupby(csv.DictReader(handle, delimiter="\t"), key=lambda row: row["region_id"])
        group_id, rows = next(groups, (None, None))
        for region, record in loci:
            sizes, triplets = Counter(), defaultdict(dict)
            if region.region_id == group_id:
                anchors = record.get("cpg_anchors")
                if anchors is None:
                    anchors = cpg_positions(fasta.fetch(region.chrom,region.start,region.end),region.start)
                indices = {p:i for i,p in enumerate(anchors)}
                for row in rows:
                    cluster = row["cluster"]
                    if cluster == "unassigned":
                        continue
                    sizes[cluster] += 1
                    sites = anchors
                    if "cpg_anchors" in row:
                        sites = map(int, filter(None,row["cpg_anchors"].split(",")))
                    present = {}
                    for pos, call in zip(sites,row["calls"],strict=True):
                        if pos in indices and call in ("0","1"):
                            present[indices[pos]] = int(call)
                    for i, bit in present.items():
                        if i+1 in present and i+2 in present:
                            unit = tuple(anchors[i:i+3])
                            pattern = 4*bit + 2*present[i+1] + present[i+2]
                            if unit not in triplets[cluster]:
                                triplets[cluster][unit] = [0]*8
                            triplets[cluster][unit][pattern] += 1
                group_id, rows = next(groups,(None,None))
            yield ClusterCounts(region, sizes, triplets, model["settings"]["min_cluster_reads"])
        if group_id is not None:
            raise ValueError("Read assignments and model regions disagree.")


def unit_distances(a, left, b, right, min_depth):
    first, second = a.triplets.get(left,{}), b.triplets.get(right,{})
    for unit in sorted(first.keys() & second.keys()):
        ca, cb = first[unit], second[unit]
        da, db = sum(ca), sum(cb)
        if min(da, db) >= min_depth:
            yield unit, da, db, compare_counts(ca, cb)["epiallele_distance"]


REGION_COLUMNS = ["region_id","chrom","start","end","cluster_a","cluster_b",
                  "reads_a","reads_b","min_complete_depth","n_eligible_units","median_ed","status"]
UNIT_COLUMNS = ["region_id","chrom","start","end","cpg_anchors","cluster_a","cluster_b",
                "depth_a","depth_b","epiallele_distance"]


def summary_row(a, left, b, right, values, depth):
    r = a.region
    if left is None or right is None:
        status = "insufficient_supported_clusters"
    else:
        status = "ok" if values else "no_shared_eligible_units"
    return [r.region_id,r.chrom,r.start,r.end,left or "NA",right or "NA",
            a.sizes.get(left,0), b.sizes.get(right,0),depth,len(values),median(values) if values else "NA",status]


def within_cluster_ed(directory, model_path, reference, depth, top):
    with ExitStack() as stack:
        summary = stack.enter_context(tsv_output(directory/"region_ed.tsv",REGION_COLUMNS))
        units = stack.enter_context(tsv_output(directory/"unit_ed.tsv.gz",UNIT_COLUMNS))
        ranked = stack.enter_context(tsv_output(directory/"top_units.tsv",["rank",*UNIT_COLUMNS]))
        for data in counts_by_region(directory,model_path,reference):
            left, right = (data.supported() + [None,None])[:2]
            values = []
            for unit, da, db, ed in unit_distances(data,left,data,right,depth):
                row = [data.region.region_id,data.region.chrom,unit[0],unit[-1]+2,",".join(map(str,unit)),
                       left,right,da,db,ed]
                units.writerow(row)
                values.append(row)
            summary.writerow(summary_row(data,left,data,right,[r[-1] for r in values],depth))
            values.sort(key=lambda row:(-row[-1],row[2]))
            for rank, row in enumerate(values[:top],1):
                ranked.writerow([rank,*row])


def between_cluster_ed(directory, reference, depth, labels):
    stages = [directory/name for name in ("control","test")]
    a, b = (counts_by_region(d,d/"model.json",reference) for d in stages)
    with tsv_output(directory/"cluster_comparisons.tsv",["sample_a","sample_b",*REGION_COLUMNS]) as writer:
        for first, second in zip(a,b,strict=True):
            if first.region != second.region:
                raise ValueError("Independent fits used different loci.")
            left, right = first.supported(), second.supported()
            for ca, cb in product(left or [None], right or [None]):
                values = [ed for _,_,_,ed in unit_distances(first,ca,second,cb,depth)]
                writer.writerow([*labels,*summary_row(first,ca,second,cb,values,depth)])
