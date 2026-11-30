"""Merge sorted single-sample unit tables, then use the established ED region ranking."""
import csv
import gzip
import json

from .coordinates import _unit_size
from .discover import discover_regions
from .metrics import compare_counts
from .modbam import _digest
from .output import METRIC_SUMMARY_COLUMNS
from .stats import unit_columns
from .tables import new_results, tsv_output


def open_stats(path):
    table = path/"units.tsv.gz" if path.is_dir() else path
    meta = json.loads(table.with_name("stats.json").read_text())
    if (not isinstance(meta, dict) or meta.get("schema") != "methyldiver.stats/1"
            or not isinstance(meta.get("config"), dict) or not isinstance(meta.get("sample"), str)
            or not isinstance(meta.get("contigs"), dict) or not isinstance(meta.get("reference_sha256"), dict)
            or meta["reference_sha256"].keys() != meta["contigs"].keys()
            or meta["config"].get("modification") not in ("5mC", "5hmC")
            or _digest(table) != meta.get("units_sha256")):
        raise ValueError(f"{table}: expected a MethylDiver stats table matching its stats.json.")
    _unit_size(meta["config"].get("k"))
    return table, meta


def eligible_units(handle, meta, min_depth):
    k = meta["config"]["k"]
    columns = unit_columns(k)
    rows = csv.reader(handle, delimiter="\t")
    if next(rows, None) != columns:
        raise ValueError("Unit table columns disagree with stats.json.")
    previous = None
    for row in rows:
        if len(row) != len(columns):
            raise ValueError("Invalid stats table row width.")
        _, chrom, start, end, anchor_text, depth = row[:6]
        anchors = tuple(map(int, anchor_text.split(",")))
        key = chrom, anchors
        if (len(anchors) != k or tuple(sorted(set(anchors))) != anchors or int(start) != anchors[0]
                or int(end) != anchors[-1]+2 or anchors[0] < 0 or int(end) > meta["contigs"].get(chrom,0)
                or (previous is not None and key <= previous)):
            raise ValueError("Invalid or unsorted unit coordinates.")
        previous = key
        counts = tuple(map(int, row[8:]))
        if min(counts) < 0 or int(depth) != sum(counts):
            raise ValueError("Invalid complete-pattern counts or depth.")
        if int(depth) >= min_depth:
            yield key, counts, row[6], row[7]


def discover_stats(args):
    if args.min_depth < 1:
        raise ValueError("--min-depth must be positive.")
    a, ma = open_stats(args.control)
    b, mb = open_stats(args.test)
    if any(ma["config"][name] != mb["config"][name] for name in ("k","modification")):
        raise ValueError("Both stats inputs must use the same unit size and modification.")
    common = ma["contigs"].keys() & mb["contigs"].keys()
    for chrom in common:
        if ma["reference_sha256"][chrom] != mb["reference_sha256"][chrom]:
            raise ValueError(f"Stats inputs use different reference sequences on {chrom}.")
    provenance = {role:dict(path=str(path.resolve()), sample=m["sample"], config=m["config"],
                            units_sha256=m["units_sha256"]) for role,path,m in (("control",a,ma),("test",b,mb))}
    with new_results(args.output) as stage:
        paired = stage/"three_metrics.tsv"
        matched = 0
        with gzip.open(a,"rt") as ah, gzip.open(b,"rt") as bh, tsv_output(paired, METRIC_SUMMARY_COLUMNS) as writer:
            ai, bi = eligible_units(ah, ma, args.min_depth), eligible_units(bh, mb, args.min_depth)
            left, right = next(ai,None), next(bi,None)
            while left is not None and right is not None:
                if left[0] < right[0]:
                    left = next(ai,None)
                elif right[0] < left[0]:
                    right = next(bi,None)
                else:
                    (chrom, anchors), ca, beta_a, entropy_a = left
                    _, cb, beta_b, entropy_b = right
                    effect = compare_counts(ca, cb)
                    start, end = anchors[0], anchors[-1]+2
                    writer.writerow([f"{chrom}:{start}-{end}", chrom, start, end, ",".join(map(str,anchors)),
                        beta_a,beta_b,effect["delta_beta"],entropy_a,entropy_b,
                        effect["delta_entropy"],effect["epiallele_distance"]])
                    matched += 1
                    left, right = next(ai,None), next(bi,None)
        # The ranker uses the same contig lengths for terminal bins as native BAM discovery.
        reference = {"contigs":[{"chrom":c,"length":ma["contigs"][c]} for c in sorted(common)]}
        summary = discover_regions(paired, stage/"ranking", window_size=args.window_size, min_units=args.min_units,
            min_ed=args.min_ed, top=args.top, regions_bed=args.regions_bed, source_metadata=reference)
        for file in (stage/"ranking").iterdir():
            file.rename(stage/file.name)
        (stage/"ranking").rmdir()
        summary["input"]["path"] = str((args.output/paired.name).resolve())
        summary.update(stats_inputs=provenance, matched_units=matched, min_depth=args.min_depth,
                       depth_filter="complete-read depth in each sample, after each stats table's extraction filter",
                       direction="test minus control")
        (stage/"discovery_summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    return summary
