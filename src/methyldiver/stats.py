"""Reusable single-sample CpG-unit counts and within-sample pattern searches."""
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import heapq
from itertools import groupby
import json
from pathlib import Path
import statistics

import pysam

from . import __version__
from .coordinates import DEFAULT_WINDOW_SIZE, MAX_DENSE_COUNT_CELLS, cpg_positions, sliding_units
from .full_read import contig_digest
from .metrics import metrics
from .modbam import (Region, _digest, _extract, _index_path, _validate_parameters, parse_region,
                     read_regions_bed, require_modification)
from .regions import plan_regions, validate_regions
from .tables import new_results, tsv_output


def add_stats_command(commands):
    cmd = commands.add_parser("stats", help="Write reusable single-sample CpG-unit counts, methylation and entropy.")
    cmd.add_argument("--input", type=Path, required=True, metavar="BAM")
    cmd.add_argument("--reference", type=Path, required=True, metavar="FASTA")
    cmd.add_argument("--output", type=Path, required=True, metavar="DIR")
    scope = cmd.add_mutually_exclusive_group()
    scope.add_argument("--regions-bed", type=Path, help="Nonoverlapping BED3/BED4 intervals.")
    scope.add_argument("--region", action="append", help="BED0 CHROM:START-END, repeatable.")
    scope.add_argument("--genome", action="store_true", help="Analyze all BAM contigs [default without intervals].")
    cmd.add_argument("--sample-label", help="Sample identifier [BAM stem].")
    cmd.add_argument("--N", dest="k", type=int, default=3, help="Consecutive reference CpGs per unit, 1–10 [3].")
    cmd.add_argument("--modification", choices=("5mC", "5hmC"), default="5mC", help="CpG modification [5mC].")
    cmd.add_argument("--call-threshold", type=float, default=0.8, help="Binary call confidence [0.8].")
    cmd.add_argument("--min-mapq", type=int, default=20, help="Minimum alignment quality [20].")
    cmd.add_argument("--min-base-quality", type=int, default=10, help="Minimum base quality [10].")
    cmd.add_argument("--min-depth", type=int, default=1, help="Complete reads required per saved unit [1].")
    cmd.add_argument("--threads", type=int, default=8, help="Worker processes [8].")
    cmd.add_argument("--max-reads-per-region", type=int, default=100000, help="Maximum reads fetched per chunk [100000].")
    cmd.add_argument("--max-pattern-evaluations", type=int, default=5000000, help="Maximum candidate calls per chunk [5000000].")
    cmd.add_argument("--patterns", help="Optional comma-separated patterns to rank by co-occurrence, e.g. 000,111.")
    cmd.add_argument("--min-units", type=int, default=30, help="Eligible units per pattern-search region [30].")
    cmd.add_argument("--top", type=int, default=100, help="Maximum pattern-search regions to save [100].")


def unit_columns(k):
    return ["region_id", "chrom", "start", "end", "cpg_anchors", "complete_depth", "beta", "entropy",
            *(f"n_{i:0{k}b}" for i in range(2**k))]


def extract_chunk(job, bam_path, reference, config):
    k = config["k"]
    names = [f"{i:0{k}b}" for i in range(2**k)]
    rows, qc = [], Counter()
    with pysam.AlignmentFile(str(bam_path), "rb", index_filename=str(_index_path(bam_path))) as bam, \
            pysam.FastaFile(str(reference)) as fasta:
        for part in job["parts"]:
            region = Region(part["chrom"], part["start"], part["end"], part["region_id"])
            anchors = cpg_positions(fasta.fetch(region.chrom, region.start, region.end), region.start)
            units = list(sliding_units(anchors, k))
            if len(units) != part["n_units"]:
                raise ValueError(f"Reference changed after planning {region.region_id}.")
            counts, part_qc = _extract(bam, region, anchors, units, config)
            qc.update(part_qc)
            for unit, observed in zip(units, counts):
                values = [observed[name] for name in names]
                depth = sum(values)
                if depth >= config["min_depth"]:
                    m = metrics(values)
                    rows.append((region.region_id, region.chrom, unit[0], unit[-1]+2,
                                 ",".join(map(str,unit)), depth, m["beta"], m["entropy"], *values))
    return rows, qc


def chunk_results(jobs, args, config):
    params = args.input, args.reference, config
    if args.threads == 1 or len(jobs) <= 1:
        for job in jobs:
            yield extract_chunk(job, *params)
        return
    # Bound finished batches waiting behind an earlier chunk; emit in reference order.
    with ProcessPoolExecutor(max_workers=min(args.threads, len(jobs))) as pool:
        pending = deque()
        for job in jobs:
            pending.append(pool.submit(extract_chunk, job, *params))
            if len(pending) >= 2*args.threads:
                yield pending.popleft().result()
        for future in pending:
            yield future.result()


def pattern_search(stage, patterns, regions, genome, min_units, top):
    by_id = {r.region_id:r for r in regions}
    def key(row):
        region = by_id[row["region_id"]]
        if not genome:
            return region
        start = int(row["start"]) // DEFAULT_WINDOW_SIZE * DEFAULT_WINDOW_SIZE
        end = min(region.end, start + DEFAULT_WINDOW_SIZE)
        if int(row["end"]) <= end:
            return Region(region.chrom, start, end)
        return None

    heap = []
    with gzip.open(stage/"units.tsv.gz", "rt") as handle:
        # Boundary-crossing triplets occur at the end of their window.
        for index, (region, rows) in enumerate(groupby(csv.DictReader(handle, delimiter="\t"), key)):
            if region is None:
                continue
            scores = [min(int(row["n_"+p]) for p in patterns)/int(row["complete_depth"]) for row in rows]
            if len(scores) < min_units:
                continue
            median = statistics.median(scores)
            if median > 0:
                heapq.heappush(heap, (median, len(scores), -index, region))
                if len(heap) > top:
                    heapq.heappop(heap)
    with tsv_output(stage/"ranked_patterns.tsv", ["rank","region_id","chrom","start","end","n_units","median_min_frequency"]) as table, \
            (stage/"top_regions.bed").open("w") as bed:
        for rank, (score, n, _, region) in enumerate(sorted(heap, reverse=True), 1):
            table.writerow([rank, region.region_id, region.chrom, region.start, region.end, n, score])
            bed.write(f"{region.chrom}\t{region.start}\t{region.end}\t{region.region_id}\n")


def run_stats(args):
    k, _ = _validate_parameters(args.k, args.call_threshold, args.min_mapq, args.min_base_quality,
                                args.min_depth, 1, args.max_reads_per_region, args.max_pattern_evaluations)
    if min(args.threads, args.min_units, args.top) < 1:
        raise ValueError("Threads, minimum units and top must be positive.")
    patterns = args.patterns.split(",") if args.patterns is not None else []
    if len(set(patterns)) != len(patterns) or any(len(p) != k or set(p)-set("01") for p in patterns):
        raise ValueError("--patterns requires distinct binary strings of length N.")
    config = {key: getattr(args, key) for key in ("k","modification","call_threshold","min_mapq",
              "min_base_quality","min_depth","max_reads_per_region","max_pattern_evaluations")}
    sample = args.sample_label or args.input.stem
    if any(c in sample for c in "\t\r\n"):
        raise ValueError("Invalid sample label.")
    genome = not (args.regions_bed or args.region)
    index = _index_path(args.input)
    inputs = [args.input, index, args.reference, Path(str(args.reference)+".fai")]
    if args.regions_bed:
        inputs.append(args.regions_bed)
    def identities():
        return [(p.stat().st_size, p.stat().st_mtime_ns) for p in inputs]
    before = identities()
    with new_results(args.output) as stage:
        with pysam.AlignmentFile(str(args.input), "rb", index_filename=str(index)) as bam, pysam.FastaFile(str(args.reference)) as fasta:
            if not bam.is_bam or bam.header.to_dict().get("HD",{}).get("SO") != "coordinate":
                raise ValueError("stats requires a coordinate-sorted, indexed modBAM.")
            lengths = dict(zip(bam.references, bam.lengths))
            if genome:
                regions = [Region(chrom, 0, length) for chrom, length in lengths.items()]
            else:
                regions = read_regions_bed(args.regions_bed) if args.regions_bed else [parse_region(r) for r in args.region]
            regions.sort(key=lambda r: (r.chrom, r.start))
            validate_regions(regions, [dict(zip(fasta.references, fasta.lengths)), lengths])
            contigs = {r.chrom:lengths[r.chrom] for r in regions}
            signatures = {c:contig_digest(fasta,c,n) for c,n in contigs.items()}
            jobs, reports = plan_regions(fasta, regions, k, min(10000, MAX_DENSE_COUNT_CELLS//2**k), 100000)
        qc = Counter()
        saved = 0
        with tsv_output(stage/"units.tsv.gz", unit_columns(k)) as writer:
            for rows, part_qc in chunk_results(jobs, args, config):
                writer.writerows(rows)
                saved += len(rows)
                qc.update(part_qc)
        require_modification({sample:qc}, args.modification)
        if before != identities():
            raise ValueError("An input changed during stats extraction.")
        meta = dict(schema="methyldiver.stats/1", package_version=__version__, sample=sample, config=config,
                    contigs=contigs, reference_sha256=signatures, units_sha256=_digest(stage/"units.tsv.gz"),
                    input=str(args.input.resolve()), scope="genome" if genome else "regions",
                    n_reference_units=sum(r["n_units"] for r in reports), n_saved=saved,
                    patterns=patterns, pattern_min_units=args.min_units, pattern_top=args.top)
        if patterns:
            pattern_search(stage, patterns, regions, genome, args.min_units, args.top)
        (stage/"stats.json").write_text(json.dumps(meta, indent=2)+"\n")
    print(f"methyldiver: stats complete | {saved:,} eligible units | {args.output}")
