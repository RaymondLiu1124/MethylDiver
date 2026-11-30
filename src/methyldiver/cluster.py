"""Select, fit and apply frozen regional methylation-pattern medoids."""
from argparse import Namespace
from collections import Counter
from contextlib import ExitStack, contextmanager
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import repeat
import json
from math import fsum
from pathlib import Path

import pysam

from . import __version__, full_read, partial_reuse
from .cluster_ed import between_cluster_ed, within_cluster_ed
from .tables import new_results
from .coordinates import DEFAULT_WINDOW_SIZE, cpg_positions
from .modbam import (Region, _index_path, _validate_parameters, decode_calls, eligible_reads,
                     modification_config, read_regions_bed, require_modification)

SCHEMA = "methyldiver.cluster/2"
ALGORITHM = "weighted_pam_normalized_hamming"
LEGACY = ("methyldiver.cluster/1", "weighted_pam_two_normalized_hamming")
SETTINGS = dict(modification="5mC", call_threshold=0.8, min_mapq=20, min_base_quality=10,
                min_complete_reads=5, min_cluster_reads=2, max_reads_per_region=100000)
STATUSES = {"fitted", "no_coverage", "fewer_than_three_cpgs", "insufficient_complete_reads",
            "one_distinct_pattern", "insufficient_distinct_patterns", "insufficient_cluster_support"}
REASONS = ("all_missing", "partial", "no_model", "tie")
WINDOW_RECORDS = "window_models.jsonl.gz"
DEFAULT_CLUSTERS = "2"


def add_cluster_command(commands):
    group = commands.add_parser("cluster", help="Fit read clusters, apply a saved model or compare independent fits.")
    modes = group.add_subparsers(dest="mode", required=True, title="Commands")
    descriptions = {"fit": "Learn medoids independently in genome windows or BED intervals.",
                    "apply": "Assign reads to frozen regional medoids.",
                    "compare": "Compare every supported cluster pair between two independent fits."}
    for mode, description in descriptions.items():
        parser = modes.add_parser(mode, allow_abbrev=False, help=description)
        if mode == "compare":
            parser.add_argument("--control", type=Path, required=True, help="First indexed modBAM.")
            parser.add_argument("--test", type=Path, required=True, help="Second indexed modBAM.")
            parser.add_argument("--control-label", default="control", help="First sample label [control].")
            parser.add_argument("--test-label", default="test", help="Second sample label [test].")
        else:
            parser.add_argument("--input", type=Path, required=True, help="Indexed coordinate-sorted modBAM.")
            parser.add_argument("--sample-label", help="Sample identifier [input filename without .bam].")
        parser.add_argument("--reference", type=Path, required=True, help="Matching indexed FASTA.")
        parser.add_argument("--output", type=Path, required=True, help="New output directory.")
        parser.add_argument("--min-depth", type=int, default=5,
                            help="Minimum complete reads in each cluster per regional triplet for ED [5].")
        parser.add_argument("--top-units", type=int, default=10, help="Highest-ED triplets per within-sample region [10].")
        if mode == "apply":
            parser.add_argument("--model", type=Path, required=True, help="model.json from cluster fit.")
            continue
        scope = parser.add_mutually_exclusive_group()
        scope.add_argument("--region-only", dest="full_read", action="store_false",
                           help="Fit clusters using only CpGs fully inside each selected interval.")
        scope.add_argument("--full-read", dest="full_read", action="store_true",
                           help="Use shared CpGs across each aligned read, including its flanks [default].")
        parser.set_defaults(full_read=None)
        parser.add_argument("--min-shared-cpgs", type=int, metavar="N",
                            help="Minimum jointly confident reference CpGs per full-read comparison [3].")
        partial_reuse.add_options(parser)
        parser.add_argument("--clusters", default=DEFAULT_CLUSTERS, metavar="K|auto",
                            help="Cluster count [%(default)s]. Use auto to test multiple counts per locus. This can take substantially longer.")
        parser.add_argument("--max-clusters", type=int, metavar="K",
                            help="Largest count tested with --clusters auto [6].")
        loci = parser.add_mutually_exclusive_group()
        loci.add_argument("--regions-bed", type=Path, help="Analyze only the supplied nonoverlapping BED3/BED4 loci.")
        loci.add_argument("--window-size", type=int, default=DEFAULT_WINDOW_SIZE, metavar="BP",
                          help="Genome-wide window size when no BED is supplied [%(default)s bp].")
        parser.add_argument("--modification", choices=("5mC", "5hmC"), help="Selected CpG modification [5mC].")
        for name, help_text in (
            ("call_threshold", "Binary-call confidence (0.5, 1]"),
            ("min_mapq", "Minimum mapping quality (0–254)"),
            ("min_base_quality", "Minimum base quality (0–254)"),
            ("min_complete_reads", "Minimum training reads per locus (complete in regional mode, usable in full-read mode)"),
            ("min_cluster_reads", "Minimum uniquely assigned training molecules per medoid"),
            ("max_reads_per_region", "Maximum alignments fetched per locus")):
            flags = ["--" + name.replace("_", "-")]
            if name == "min_complete_reads":
                flags.append("--min-training-reads")
            parser.add_argument(*flags, type=type(SETTINGS[name]),
                                help=help_text+" [%(default)s].")
        parser.set_defaults(**SETTINGS)


def fit_medoids(counts, k=2):
    """Deterministic abundance-weighted PAM on observed binary strings."""
    patterns = sorted(counts)
    if not 1 <= k <= len(patterns):
        raise ValueError("Cluster count must be between one and the number of distinct patterns.")
    values = {p: int(p, 2) for p in patterns}
    first = min(patterns, key=lambda p: (-counts[p], p))
    centers = [first]
    nearest = {p: (v ^ values[first]).bit_count() for p, v in values.items()}
    while len(centers) < k:
        seed = min(patterns, key=lambda p: (-nearest[p], -counts[p], p))
        centers.append(seed)
        for p, v in values.items():
            nearest[p] = min(nearest[p], (v ^ values[seed]).bit_count())
    current = tuple(sorted(centers))
    score = sum(counts[p] * nearest[p] for p in patterns)
    weights = [counts[p] for p in patterns]
    while score:
        best_score, best = score, current
        for removed in current:
            kept = [m for m in current if m != removed]
            # Cost of keeping all but the removed center, reused across candidates.
            remaining = [min(((v ^ values[m]).bit_count() for m in kept), default=len(first)+1)
                         for v in values.values()]
            for candidate in patterns:
                if candidate in current:
                    continue
                x = values[candidate]
                cost = sum(n * min(d, (v ^ x).bit_count())
                           for v, n, d in zip(values.values(), weights, remaining))
                if cost <= best_score and cost < score:
                    trial = tuple(sorted([*kept, candidate]))
                    if (cost, trial) < (best_score, best):
                        best_score, best = cost, trial
        if best_score == score:
            break
        score, current = best_score, best
    return list(current), score


def assign(pattern, medoids):
    empty = (None,) * (len(medoids) + 1)
    if not pattern or set(pattern) == {"."}:
        return "unassigned", "all_missing", *empty
    if "." in pattern:
        return "unassigned", "partial", *empty
    if not medoids:
        return "unassigned", "no_model", *empty
    x = int(pattern, 2)
    mismatches = [(x ^ int(m, 2)).bit_count() for m in medoids]
    distances = [v / len(pattern) for v in mismatches]
    ordered = sorted(mismatches)
    margin = (ordered[1] - ordered[0]) / len(pattern) if len(medoids) > 1 else None
    if margin == 0:
        return "unassigned", "tie", *distances, margin
    return f"C{mismatches.index(ordered[0])+1}", "", *distances, margin


@dataclass
class Candidate:
    k: int
    status: str
    medoids: tuple = ()
    cost: float | None = None
    support: tuple = ()
    ties: int | None = None
    score: float | None = None


def silhouette(groups, total):
    """Mean over complete molecules, assigning zero to ties and singletons."""
    # Summing Hamming distances requires only the per-CpG counts in each group.
    n_sites = len(next(iter(groups[0])))
    sizes = [sum(g.values()) for g in groups]
    ones = [[sum(n for p, n in g.items() if p[j] == "1") for j in range(n_sites)] for g in groups]
    contributions = []
    for own, group in enumerate(groups):
        if sizes[own] == 1:
            continue
        for pattern, count in sorted(group.items()):
            sums = [sum(size-v if bit == "1" else v for bit, v in zip(pattern, column))
                    for size, column in zip(sizes, ones)]
            a = sums[own] / (sizes[own]-1)
            b = min(s / size for i, (s, size) in enumerate(zip(sums, sizes)) if i != own)
            contributions.append(count * (b-a) / max(a,b) if max(a,b) else 0.0)
    return fsum(contributions) / total


def evaluate(counts, n_reads, n_cpgs, settings, k, *, score=False):
    complete = sum(counts.values())
    if n_cpgs < 3:
        return Candidate(k, "fewer_than_three_cpgs")
    if not n_reads:
        return Candidate(k, "no_coverage")
    if complete < settings["min_complete_reads"]:
        return Candidate(k, "insufficient_complete_reads")
    if len(counts) < k:
        return Candidate(k, "one_distinct_pattern" if len(counts) == 1 else "insufficient_distinct_patterns")
    medoids, cost = fit_medoids(counts, k)
    groups = [Counter() for _ in medoids]
    ties = 0
    for pattern, n in counts.items():
        cluster, reason, *_ = assign(pattern, medoids)
        if reason:
            ties += n
        else:
            groups[int(cluster[1:])-1][pattern] = n
    support = tuple(sum(g.values()) for g in groups)
    status = "fitted" if min(support) >= settings["min_cluster_reads"] else "insufficient_cluster_support"
    value = None
    if score and status == "fitted" and k > 1:
        value = silhouette(groups, complete)
    return Candidate(k, status, tuple(medoids), cost, support, ties, value)


def select_count(candidates):
    valid = (c for c in candidates if c.status == "fitted")
    # A single group is the no-split baseline. A split must improve on zero.
    return max(valid, key=lambda c: (round(c.score or 0, 12), -c.k), default=None)


def fit_region(counts, n_reads, n_cpgs, settings, k=2):
    result = evaluate(counts, n_reads, n_cpgs, settings, k)
    return (result.status, list(result.medoids), result.cost) if result.status == "fitted" else (result.status, [], None)


def validate_settings(s):
    if not isinstance(s, dict) or s.keys() != SETTINGS.keys():
        raise ValueError("Invalid clustering model settings.")
    modification_config(s["modification"])
    _validate_parameters(3, s["call_threshold"], s["min_mapq"], s["min_base_quality"],
                         s["min_complete_reads"], 1, s["max_reads_per_region"], 1)
    if type(s["min_cluster_reads"]) is not int or s["min_cluster_reads"] < 1:
        raise ValueError("min_cluster_reads must be a positive integer.")


def check_regions(regions):
    if not regions or len({r.region_id for r in regions}) != len(regions):
        raise ValueError("Supply nonempty regions with unique region IDs.")
    ordered = sorted(regions, key=lambda r: (r.chrom, r.start))
    if any(a.chrom == b.chrom and a.end > b.start for a, b in zip(ordered, ordered[1:])):
        raise ValueError("Clustering regions overlap.")


@dataclass
class WindowGrid:
    contigs: list
    size: int

    def __post_init__(self):
        if type(self.size) is not int or self.size < 1:
            raise ValueError("Window size must be a positive integer in bp.")
        if not self.contigs or len({chrom for chrom, _ in self.contigs}) != len(self.contigs):
            raise ValueError("Genome windows require a nonempty dictionary of unique contigs.")
        for chrom, length in self.contigs:
            Region(chrom, 0, length)

    def __len__(self):
        return sum((length + self.size - 1) // self.size for _, length in self.contigs)

    def __iter__(self):
        for chrom, length in self.contigs:
            for start in range(0, length, self.size):
                yield Region(chrom, start, min(start + self.size, length))


def model_region(model, record):
    k, limit = model["clusters"], model["max_clusters"]
    region = Region(record["chrom"], record["start"], record["end"], record["region_id"])
    if model["schema"] == full_read.IDENTITY[0]:
        if (not region.name or type(record["contig_length"]) is not int
                or record["contig_length"] < region.end or record["fit_status"] not in full_read.STATUSES
                or not isinstance(record["medoids"], list)):
            raise ValueError("Invalid full-read region in model.")
        profiles = full_read.load_profiles(record, model["min_shared_cpgs"])
        if record["fit_status"] == "fitted":
            if not 1 <= len(profiles) <= limit or (k != "auto" and len(profiles) != k):
                raise ValueError("Invalid full-read medoid count.")
        elif profiles:
            raise ValueError("Failed region unexpectedly contains medoids.")
        return region
    anchors, medoids = record["cpg_anchors"], record["medoids"]
    if (not region.name or not isinstance(anchors, list) or
            any(type(p) is not int or not region.start <= p < region.end-1 for p in anchors) or
            anchors != sorted(set(anchors)) or record["fit_status"] not in STATUSES or
            not isinstance(medoids, list)):
        raise ValueError("Invalid region or CpG anchors in model.")
    if record["fit_status"] == "fitted":
        if (len(anchors) < 3 or not 1 <= len(medoids) <= limit or
                (k != "auto" and len(medoids) != k) or medoids != sorted(set(medoids)) or
                any(not isinstance(m, str) or len(m) != len(anchors) or set(m)-set("01") for m in medoids)):
            raise ValueError("Invalid fitted medoids in model.")
    elif medoids:
        raise ValueError("Failed region unexpectedly contains medoids.")
    return region


def read_window_models(path, grid, model):
    digest = hashlib.sha256()
    try:
        with gzip.open(path, "rb") as records:
            for expected, line in zip(grid, records, strict=True):
                digest.update(line)
                record = json.loads(line)
                region = model_region(model, record)
                if ((region.chrom, region.start, region.end, region.name) !=
                        (expected.chrom, expected.start, expected.end, expected.region_id)):
                    raise ValueError(f"Window model does not match the saved grid at {expected.region_id}.")
                yield region, record
            if digest.hexdigest() != model["regions_sha256"]:
                raise ValueError("Window records do not match model.json.")
    except (EOFError, KeyError, TypeError, AttributeError, ValueError) as exc:
        raise ValueError(f"Invalid window model in {path.name}: {exc}") from exc


@contextmanager
def write_window_models(directory, model):
    digest = hashlib.sha256()
    with gzip.open(directory/WINDOW_RECORDS, "wb", compresslevel=4) as records:
        def write(record):
            line = (json.dumps(record, separators=(",", ":")) + "\n").encode("utf-8")
            records.write(line)
            digest.update(line)
        yield write
    model["regions_sha256"] = digest.hexdigest()


def load_model(path):
    model = json.loads(path.read_text())
    try:
        identity = model["schema"], model["algorithm"]
        full = identity == full_read.IDENTITY
        expected_assignment = full_read.ASSIGNMENT if full else "complete_only_untied"
        reuse = identity == (partial_reuse.SCHEMA, ALGORITHM)
        if reuse:
            partial_reuse.validate(model["partial_reuse"])
            expected_assignment = "complete_nearest_then_partial_exact"
        elif "partial_reuse" in model:
            raise ValueError("Unexpected partial reuse settings in model.")
        if (identity not in (LEGACY, (SCHEMA, ALGORITHM), full_read.IDENTITY, (partial_reuse.SCHEMA, ALGORITHM)) or
                model["assignment"] != expected_assignment):
            raise ValueError("Unsupported clustering model schema, algorithm or assignment mode.")
        if full and (type(model["min_shared_cpgs"]) is not int or model["min_shared_cpgs"] < 1):
            raise ValueError("Invalid full-read minimum shared CpG count.")
        if identity == LEGACY:
            model["clusters"] = model["max_clusters"] = 2
        k, limit = model["clusters"], model["max_clusters"]
        if type(limit) is not int or limit < 1 or (k != "auto" and (type(k) is not int or k != limit)):
            raise ValueError("Invalid cluster count in model.")
        validate_settings(model["settings"])
        if "regions_file" in model:
            if model["regions_file"] != WINDOW_RECORDS or "regions" in model:
                raise ValueError("Invalid window model layout.")
            grid = WindowGrid(model["contigs"], model["window_size"])
            return model, read_window_models(path.with_name(WINDOW_RECORDS), grid, model), len(grid)
        if not isinstance(model["regions"], list):
            raise ValueError("Invalid clustering model regions.")
        regions = [model_region(model, record) for record in model["regions"]]
        check_regions(regions)
    except (KeyError, TypeError, AttributeError) as exc:
        raise ValueError(f"Malformed clustering model: {exc}") from exc
    return model, zip(regions, model["regions"]), len(regions)


def tsv(stack, directory, name, columns):
    handle = stack.enter_context((directory/name).open("w", newline="", encoding="utf-8"))
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(columns.split())
    return writer


def analyze_regions(args, model, loci, fasta, bam, dest, stack, label, save_record):
    fitting = args.mode == "fit"
    settings = model["settings"]
    requested, limit = model["clusters"], model["max_clusters"]
    selecting = fitting and requested == "auto"
    reuse = model.get("partial_reuse")
    use_flank = reuse and reuse["mode"] == "flank"
    if selecting:
        selection = tsv(stack, dest, "cluster_selection.tsv",
            "sample region_id k eligible_reads complete_reads distinct_patterns status "
            "cluster_support tied_reads mismatch_cost adjusted_silhouette recommended")
    cluster_names = [f"C{i}" for i in range(1, limit+1)]
    reads_out = tsv(stack, dest, "assignments.tsv",
        "sample region_id read_group read_id calls observed_cpgs model_cpgs cluster reason "
        + " ".join("distance_"+c for c in cluster_names) + " margin"
        + (" assignment_method exact_candidate_count exact_candidate_ids informative_flank_sites pairwise_flank_evidence" if reuse else ""))
    summary = tsv(stack, dest, "regions.tsv",
        "sample region_id fit_status model_cpgs fetched excluded_flags excluded_mapq eligible "
        "complete partial all_missing distinct_complete_patterns used_to_fit "
        + " ".join("assigned_"+c for c in cluster_names) + " unassigned ties no_model"
        + (" " + " ".join(f"{method}_{c}" for method in partial_reuse.METHODS for c in cluster_names)
           + " " + " ".join("unassigned_"+reason for reason in partial_reuse.REASONS)
           + " assigned_denominator complete_assigned_denominator" if reuse else ""))
    patterns = tsv(stack, dest, "patterns.tsv", "sample region_id pattern complete_reads")
    total_qc = Counter()
    for r, record in loci:
        if r.chrom not in bam.references or r.chrom not in fasta.references:
            raise ValueError(f"{r.region_id}: contig missing from BAM or FASTA.")
        length = fasta.get_reference_length(r.chrom)
        if length != bam.get_reference_length(r.chrom) or r.end > length:
            raise ValueError(f"{r.region_id}: incompatible reference length or boundaries.")
        seq = fasta.fetch(r.chrom, r.start, r.end).upper()
        anchors = cpg_positions(seq, r.start)
        digest = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if not fitting:
            if anchors != record["cpg_anchors"] or digest != record.get("reference_sha256") or length != record.get("contig_length"):
                raise ValueError(f"{r.region_id}: model/reference mismatch in anchors, sequence or contig length.")
        anchor_set = set(anchors)
        flank_calls, states = {}, {}
        if use_flank:
            windows, positions = partial_reuse.flank_reference(fasta, r, length, reuse["flank_window"])
            flank_set = set(positions)
            anchor_set.update(flank_set)
            if not fitting:
                if record.get("flank_windows") != windows or record.get("flank_coordinates") != "BED0_forward_C":
                    raise ValueError(f"{r.region_id}: frozen flank reference mismatch.")
                try:
                    states = partial_reuse.supported_states(record["flank_profiles"], positions, len(record["medoids"]), reuse)
                except (KeyError, TypeError) as exc:
                    raise ValueError(f"Malformed frozen flank profiles: {exc}") from exc
        qc, counts = Counter(), Counter()
        rows = []
        for read in eligible_reads(bam, r, settings, qc):
            calls, _ = decode_calls(read, anchor_set, settings["call_threshold"],
                                    settings["min_base_quality"], qc, settings["modification"])
            pattern = "".join("." if calls.get(a) is None else str(calls[a]) for a in anchors)
            rg = read.get_tag("RG") if read.has_tag("RG") else ""
            rows.append((rg, read.query_name, pattern))
            if use_flank:
                flank_calls[rg,read.query_name] = {p:v for p,v in calls.items() if p in flank_set and v is not None}
            if pattern and "." not in pattern:
                counts[pattern] += 1
        total_qc.update(qc)
        if selecting:
            candidates = [evaluate(counts, qc["reads_eligible"], len(anchors), settings, k, score=True)
                          for k in range(1, limit+1)]
            winner = select_count(candidates)
            for c in candidates:
                selection.writerow([label, r.region_id, c.k, qc["reads_eligible"], sum(counts.values()),
                    len(counts), c.status, ",".join(map(str, c.support)), c.ties, c.cost,
                    c.score, int(c is winner)])
            chosen = winner or candidates[0]
            status = chosen.status
            medoids = list(chosen.medoids) if winner else []
            cost = chosen.cost if winner else None
        elif fitting:
            status, medoids, cost = fit_region(counts, len(rows), len(anchors), settings, requested)
        if fitting:
            record = dict(region_id=r.region_id, chrom=r.chrom, start=r.start,
                end=r.end, contig_length=length, reference_sha256=digest, cpg_anchors=anchors,
                medoids=medoids, fit_status=status, training_mismatch_cost=cost)
        else:
            status, medoids = record["fit_status"], record["medoids"]
        if fitting and use_flank:
            profiles = partial_reuse.learn_profiles(rows, medoids, flank_calls, positions, reuse, assign)
            record.update(flank_coordinates="BED0_forward_C", flank_windows=windows, flank_profiles=profiles)
            states = partial_reuse.supported_states(profiles,positions,len(medoids),reuse)
        if fitting:
            save_record(record)
        outcomes, methods, inputs = Counter(), Counter(), Counter()
        for rg, name, pattern in sorted(rows):
            cluster, reason, *distances = assign(pattern, medoids)
            observed = len(pattern)-pattern.count(".")
            inputs["all_missing" if not observed else "partial" if "." in pattern else "complete"] += 1
            audit = []
            if reuse:
                if not pattern or "." in pattern:
                    decision = partial_reuse.decide(pattern, medoids, flank_calls.get((rg,name),{}), states, reuse)
                    cluster,reason = decision.cluster,decision.reason
                else:
                    ids = tuple(f"C{j+1}" for j,m in enumerate(medoids) if m == pattern)
                    decision = partial_reuse.Decision(cluster,reason,"" if reason else "complete_nearest",ids)
                audit = decision.audit()
                if decision.method:
                    methods[decision.method,cluster] += 1
            outcomes[reason or cluster] += 1
            reads_out.writerow([label, r.region_id, rg, name, pattern, observed,
                                len(anchors), cluster, reason, *distances[:-1],
                                *([None] * (limit-len(medoids))), distances[-1], *audit])
        order = [format(n, "03b") for n in range(8)] if len(anchors) == 3 else sorted(counts)
        for pattern in order:
            patterns.writerow([label, r.region_id, pattern, counts[pattern]])
        complete = sum(counts.values())
        used = complete if fitting and status in ("fitted", "insufficient_cluster_support") else 0
        reasons = partial_reuse.REASONS if reuse else REASONS
        extra = []
        if reuse:
            extra = [*(methods[m,c] for m in partial_reuse.METHODS for c in cluster_names),
                     *(outcomes[k] for k in reasons),sum(methods.values()),
                     sum(methods["complete_nearest",c] for c in cluster_names)]
        summary.writerow([label, r.region_id, status, len(anchors), qc["reads_fetched"],
            qc["reads_excluded_flags"], qc["reads_excluded_mapq"], len(rows), complete,
            inputs["partial"], inputs["all_missing"], len(counts), used, *(outcomes[c] for c in cluster_names),
            sum(outcomes[k] for k in reasons), outcomes["tie"], outcomes["no_model"], *extra])
    require_modification({label: total_qc}, settings["modification"])


def run_cluster(args):
    if args.min_depth < 1 or args.top_units < 0:
        raise ValueError("--min-depth must be positive and --top-units must be nonnegative.")
    if args.mode == "compare":
        from .output import sample_labels
        labels = sample_labels(args.control_label, args.test_label)
        if args.regions_bed is None:
            with pysam.AlignmentFile(str(args.control), "rb") as first, pysam.AlignmentFile(str(args.test), "rb") as second:
                if dict(zip(first.references, first.lengths)) != dict(zip(second.references, second.lengths)):
                    raise ValueError("Genome-wide cluster comparison requires matching BAM contig names and lengths.")
        with new_results(args.output) as stage:
            for role, label in labels.items():
                child = Namespace(**vars(args))
                child.mode, child.input = "fit", getattr(args, role)
                child.sample_label, child.output = label, stage/role
                run_model(child, canonical_contig_order=True)
            between_cluster_ed(stage, args.reference, args.min_depth, list(labels.values()))
        print(f"methyldiver: cluster compare complete | {args.output}")
    else:
        n_loci = run_model(args)
        print(f"methyldiver: cluster {args.mode} complete | {n_loci} loci | {args.output}")


def run_model(args, *, canonical_contig_order=False):
    fitting = args.mode == "fit"
    if fitting:
        requested = getattr(args, "clusters", DEFAULT_CLUSTERS)
        if requested == "auto":
            limit = 6 if args.max_clusters is None else args.max_clusters
        else:
            if args.max_clusters is not None:
                raise ValueError("--max-clusters requires --clusters auto.")
            if not requested.isascii() or not requested.isdecimal():
                raise ValueError("--clusters requires a positive integer or auto.")
            requested = limit = int(requested)
        if limit < 1:
            raise ValueError("The cluster count must be positive.")
        settings = {name: getattr(args, name) for name in SETTINGS}
        validate_settings(settings)
        model = dict(schema=SCHEMA, software_version=__version__, algorithm=ALGORITHM,
                     assignment="complete_only_untied", settings=settings,
                     clusters=requested, max_clusters=limit)
        reuse = partial_reuse.configuration(args)
        if reuse:
            model.update(schema=partial_reuse.SCHEMA, assignment="complete_nearest_then_partial_exact", partial_reuse=reuse)
        if args.full_read is not False and reuse is None:
            minimum = 3 if args.min_shared_cpgs is None else args.min_shared_cpgs
            if minimum < 1:
                raise ValueError("--min-shared-cpgs must be positive.")
            model.update(schema=full_read.IDENTITY[0], algorithm=full_read.IDENTITY[1],
                         assignment=full_read.ASSIGNMENT, min_shared_cpgs=minimum)
        elif args.min_shared_cpgs is not None:
            raise ValueError("--min-shared-cpgs applies only to full-read clustering.")
    else:
        model, loci, n_loci = load_model(args.model)
        requested, limit = model["clusters"], model["max_clusters"]
    selecting = fitting and requested == "auto"
    label = args.sample_label if args.sample_label is not None else args.input.stem
    if not label or any(c in label for c in "\t\n\r"):
        raise ValueError("Sample label must be nonempty and contain no tabs or newlines.")
    if not Path(str(args.reference)+".fai").is_file():
        raise ValueError("Missing FASTA index (.fai).")
    index = _index_path(args.input)
    with new_results(args.output) as dest:
        with ExitStack() as stack:
            bam = stack.enter_context(pysam.AlignmentFile(str(args.input), "rb", index_filename=str(index)))
            fasta = stack.enter_context(pysam.FastaFile(str(args.reference)))
            if not bam.is_bam or bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
                raise ValueError("Input must be a coordinate-sorted BAM with @HD SO:coordinate.")
            save_record = None
            if fitting:
                if args.regions_bed is not None:
                    regions = read_regions_bed(args.regions_bed)
                    check_regions(regions)
                    model["regions"] = []
                    save_record = model["regions"].append
                else:
                    contigs = list(zip(bam.references, bam.lengths))
                    if canonical_contig_order:
                        contigs.sort()
                    regions = WindowGrid(contigs, args.window_size)
                    lengths = dict(zip(fasta.references, fasta.lengths))
                    if any(lengths.get(chrom) != length for chrom, length in contigs):
                        raise ValueError("BAM/FASTA contig names or lengths do not match.")
                    model.update(window_size=regions.size, contigs=contigs, regions_file=WINDOW_RECORDS)
                    save_record = stack.enter_context(write_window_models(dest, model))
                loci = zip(regions, repeat(None))
                n_loci = len(regions)
            if model["schema"] == full_read.IDENTITY[0]:
                full_read.analyze_full_reads(args, model, loci, fasta, bam, dest, stack, label, save_record)
            else:
                analyze_regions(args, model, loci, fasta, bam, dest, stack, label, save_record)
        if fitting:
            model["training_sample"] = label
            if selecting:
                model["selection_method"] = ("shared_cpg_silhouette_abstentions_zero"
                    if model["schema"] == full_read.IDENTITY[0] else "complete_read_weighted_silhouette_ties_zero")
            (dest/"model.json").write_text(json.dumps(model, indent=2)+"\n")
        within_cluster_ed(dest, dest/"model.json" if fitting else args.model, args.reference, args.min_depth, args.top_units)
    return n_loci
