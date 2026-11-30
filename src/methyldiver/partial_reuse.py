"""Post-fit assignment of partial regional patterns using linked training molecules."""
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
import json
import math

from .coordinates import cpg_positions

SCHEMA = "methyldiver.cluster/regional-reuse/1"
METHODS = ("complete_nearest", "partial_unique_exact", "partial_flank_supported")
REASONS = ("no_model", "no_observed_regional_cpgs", "too_few_observed_regional_cpgs",
           "single_cluster_uninformative", "no_compatible_cluster", "multiple_compatible_clusters",
           "insufficient_informative_overlap", "inconclusive_flank", "conflicting_evidence", "tie")
DEFAULTS = dict(min_observed_cpgs=3, flank_window=1000, flank_min_depth=5,
                flank_consensus=0.8, flank_min_sites=2)


def add_options(parser):
    parser.add_argument("--partial-reuse", choices=("off","regional","flank"), default="off",
                        help="Choose regional or flank to fit region-only clusters and reuse partial reads [off].")
    for name, help_text in dict(min_observed_cpgs="Minimum observed regional CpGs",
            flank_window="Flank window on each side in bp", flank_min_depth="Minimum linked reads per cluster and site",
            flank_consensus="Minimum agreeing fraction for a flank consensus (>0.5 to 1)",
            flank_min_sites="Minimum unanimous informative sites per cluster pair").items():
        parser.add_argument("--"+name.replace("_","-"), type=type(DEFAULTS[name]),
                            help=f"{help_text} [{DEFAULTS[name]}].")


def validate(config):
    if set(config) != {"mode", *DEFAULTS} or config["mode"] not in ("regional","flank"):
        raise ValueError("Invalid partial reuse configuration.")
    for key in DEFAULTS:
        v = config[key]
        if key == "flank_consensus":
            if type(v) not in (int,float) or not math.isfinite(v) or not 0.5 < v <= 1:
                raise ValueError("Flank consensus must be greater than 0.5 and at most 1.")
        elif type(v) is not int or v < 1:
            raise ValueError(f"{key} must be a positive integer.")


def configuration(args):
    if args.partial_reuse != "off" and args.full_read:
        raise ValueError("--partial-reuse is only available for regional clustering.")
    for key in DEFAULTS:
        if getattr(args,key) is not None and (args.partial_reuse == "off" or
                (key.startswith("flank_") and args.partial_reuse != "flank")):
            raise ValueError(f"--{key.replace('_','-')} requires the corresponding partial reuse mode.")
    if args.partial_reuse == "off":
        return None
    config = {key: default if getattr(args,key) is None else getattr(args,key) for key,default in DEFAULTS.items()}
    config["mode"] = args.partial_reuse
    validate(config)
    return config


def flank_reference(fasta, region, length, window):
    windows, positions = [], []
    for start,end in [(max(0,region.start-window), region.start),
                      (region.end, min(length,region.end+window))]:
        sequence = fasta.fetch(region.chrom,start,end).upper()
        windows.append(dict(start=start,end=end,sha256=sha256(sequence.encode("ascii")).hexdigest()))
        positions.extend(cpg_positions(sequence,start))
    return windows, positions


def consensus(zero, one, config):
    depth = zero + one
    if depth >= config["flank_min_depth"] and max(zero,one)/depth >= config["flank_consensus"]:
        return int(one > zero)
    return None


def learn_profiles(rows, medoids, flank_calls, positions, config, assign):
    counts = {p:[[0,0] for _ in medoids] for p in positions}
    for rg,name,pattern in rows:
        if not pattern or "." in pattern or not medoids:
            continue
        cluster, reason, *_ = assign(pattern, medoids)
        if not reason:
            index = int(cluster[1:])-1
            for p,value in flank_calls[rg,name].items():
                counts[p][index][value] += 1
    return [dict(anchor=p, clusters=[[z,o,consensus(z,o,config)] for z,o in groups])
            for p,groups in counts.items()]


def supported_states(profiles, positions, k, config):
    if not isinstance(profiles,list) or len(profiles) != len(positions):
        raise ValueError("Invalid frozen flank profile size.")
    states = {}
    for p,record in zip(positions,profiles):
        if type(record["anchor"]) is not int or p != record["anchor"] or len(record["clusters"]) != k:
            raise ValueError("Invalid frozen flank coordinates or cluster count.")
        calls = []
        for entry in record["clusters"]:
            if not isinstance(entry,list) or len(entry) != 3:
                raise ValueError("Invalid flank evidence in model.")
            z,o,c = entry
            if (type(z) is not int or type(o) is not int or min(z,o)<0 or
                    (c is not None and type(c) is not int) or consensus(z,o,config) != c):
                raise ValueError("Invalid flank counts or consensus in model.")
            calls.append(c)
        states[p] = calls
    return states


@dataclass
class Decision:
    cluster: str = "unassigned"
    reason: str = ""
    method: str = ""
    candidates: tuple = ()
    evidence: tuple = ()

    def audit(self):
        sites = {p for pair in self.evidence for key in ("a_sites","b_sites") for p in pair[key]}
        return [self.method,len(self.candidates),",".join(self.candidates),len(sites),
                json.dumps(self.evidence,separators=(",",":")) if self.evidence else ""]


def decide(pattern, medoids, flank, states, config):
    observed = [(i,v) for i,v in enumerate(pattern) if v != "."]
    candidates = tuple(i for i,m in enumerate(medoids) if all(m[j]==v for j,v in observed)) if observed else ()
    ids = tuple(f"C{i+1}" for i in candidates)
    result = Decision(candidates=ids)
    if not medoids:
        result.reason = "no_model"
    elif not observed:
        result.reason = "no_observed_regional_cpgs"
    elif len(observed)<config["min_observed_cpgs"]:
        result.reason = "too_few_observed_regional_cpgs"
    elif len(medoids)==1:
        result.reason = "single_cluster_uninformative"
    elif not candidates:
        result.reason = "no_compatible_cluster"
    else:
        wins, evidence = set(), []
        mixed = False
        if config["mode"] == "flank":
            excluded = [i for i in range(len(medoids)) if i not in candidates]
            pairs = [*combinations(candidates,2), *product(excluded,candidates)]
            for a,b in pairs:
                left, right = [], []
                for p,v in sorted(flank.items()):
                    x,y = states[p][a], states[p][b]
                    if x is not None and y is not None and x != y:
                        (left if v == x else right).append(p)
                winner = ""
                if len(left)+len(right) >= config["flank_min_sites"]:
                    if not left or not right:
                        first,second = (a,b) if left else (b,a)
                        wins.add((first,second))
                        winner = f"C{first+1}"
                    elif a in candidates and b in candidates:
                        mixed = True
                evidence.append(dict(a=f"C{a+1}", b=f"C{b+1}", a_sites=left,b_sites=right,winner=winner))
            result.evidence = tuple(evidence)
            if any(all((e,c) in wins for c in candidates) for e in excluded):
                result.reason = "conflicting_evidence"
                return result
        if len(candidates)==1:
            result.cluster, result.method = ids[0], "partial_unique_exact"
        elif config["mode"] == "regional":
            result.reason = "multiple_compatible_clusters"
        else:
            for c in candidates:
                if all((c,other) in wins for other in candidates if c != other):
                    result.cluster, result.method = f"C{c+1}", "partial_flank_supported"
                    break
            else:
                # A cycle of decisive pairwise results is also inconclusive.
                all_compared = all((a,b) in wins or (b,a) in wins for a,b in combinations(candidates,2))
                result.reason = "inconclusive_flank" if mixed or all_compared else "insufficient_informative_overlap"
    return result
