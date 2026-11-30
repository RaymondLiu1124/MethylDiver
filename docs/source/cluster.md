# Regional read clustering

Use `cluster fit` to learn representative methylation patterns at each locus. Use
`cluster apply` to assign reads from another sequencing run to the same patterns.
Without a BED, `fit` and `compare` analyze consecutive, nonoverlapping 5,000-bp
windows across all contigs in the BAM header. Windows start at zero on each contig,
and the final window ends at the contig boundary. Each interval selects overlapping reads.
By default, confident reference CpGs inside
the locus and along the aligned flanks contribute equally to read similarity, cluster-count
selection and assignment. Reads with the same promoter pattern can therefore separate
if they differ in the flanks. Use `--region-only` at fit or comparison time to restrict the
features to the interval. Apply always follows the scope recorded in the saved model.
Cluster IDs are local to a fitted interval. Interpreting them as maternal or
paternal requires independent evidence linking the clusters to parental haplotypes.

```bash
methyldiver cluster fit --input training.bam --reference genome.fa \
  --output cluster_training

methyldiver cluster apply --input heldout.bam --reference genome.fa \
  --model cluster_training/model.json --sample-label heldout --output cluster_heldout
```

Supply a coordinate-sorted BAM with an index, its indexed reference FASTA and a new
output directory. Every BAM contig in a genome-wide run must occur in the FASTA
with the same length. Use `--window-size BP` to change the window size or
`--regions-bed loci.bed` to supply specific intervals. Each interval is fitted
independently. A read overlapping two windows can contribute to both.
A genome-wide fit saves its window definitions in `model.json` and its fitted
records in `window_models.jsonl.gz`. Keep these files together when applying the model.

BED3 and BED4 use zero-based, half-open intervals. Regions must be
nonoverlapping and have unique IDs. BED4 column four supplies the ID. In BED3 the
coordinate string serves as the ID.

## Full-read comparison

An eligible primary read enters an interval when at least one aligned query
base overlaps it. An interval may contain zero CpGs. A deletion
or reference skip spanning the entire interval contributes to `excluded_gap`.
For selected reads, the existing modification caller collects confident calls
across the whole primary alignment, including both flanks. The output uses the
forward reference cytosine coordinate for either strand of each CpG dyad.

Each distance is the number of discordant calls divided by the number of reference
CpGs confidently called on both molecules. For example, one disagreement among
four shared CpGs gives a distance of 0.25, regardless of how many other CpGs
either molecule covers. The default minimum is three shared CpGs. Set
`--min-shared-cpgs N` at training time to adjust it. Apply inherits the
threshold, feature mode and medoids. It checks the sequence digest of each
analyzed contig, including the flanks.

A training read is usable when it contains at least that many confident calls.
The minimum training depth (`--min-training-reads`, default five) and minimum
untied support per cluster (`--min-cluster-reads`, default two) still apply.
Medoids are observed molecules. Candidate centers must be mutually comparable
and differ at one or more shared CpGs. Greedy initialization followed by medoid
swaps first maximizes the number of training reads comparable to every center,
then minimizes their summed nearest distances. Each distance uses its own
pair of reads' shared sites. A read needs a defined distance to every medoid
and a unique nearest medoid to receive a cluster assignment.

Use `cluster fit --clusters auto` to compare cluster counts. For the adjusted silhouette, each group mean uses
the available pairwise distances. Reads with an undefined group mean, singleton
groups and abstentions contribute zero to the average over all usable reads.

In full-read mode, `assignments.tsv` contains the exact BED0 `cpg_anchors`
and the corresponding binary `calls` for each molecule. A call outside every
training medoid is still recorded on a held-out read. Each `distance_C1`,
`distance_C2`, etc. is paired with its denominator (`shared_cpgs_C1`,
`shared_cpgs_C2`, etc.). A blank distance indicates insufficient overlap or
an unavailable medoid. `regions.tsv` reports assignment counts and reasons for
abstention. Fit adds the frozen sparse profiles in `model.json`. Selection
writes `cluster_selection.tsv` with support, ties, insufficient-overlap counts
and the sum of normalized distances among comparable reads.

## Choosing a cluster count

Both `cluster fit` and `cluster compare` fit **two clusters per region by default**.
Use `--clusters K` to request another fixed count. A region needs sufficient
read support for the requested number of clusters to produce a fitted model.

Use `--clusters auto` to select the count separately at each locus. Automatic
selection fits and scores several candidate counts and can take substantially
longer, especially across a whole genome. To narrow the search, use, for example,
`--clusters auto --max-clusters 3`. Candidate scores and recommendations are
saved in `cluster_selection.tsv`. Applying a saved model reuses its cluster count.

The search considers 1 through `--max-clusters` (default 6) on the same training
molecules at each locus. Candidates must pass the depth, distinct-pattern and
per-cluster support requirements. For each supported split, MethylDiver computes
the adjusted silhouette using distances over jointly called CpGs and
each pattern's read count. For each read it compares mean distance to other
reads in its own cluster with the lowest mean distance to another cluster.
Singletons contribute zero. Ties are excluded from those cluster means and
contribute zero to the final average over **all usable training reads**.
[Silhouette definition](https://doi.org/10.1016/0377-0427(87)90125-7)

The highest supported adjusted score wins. One cluster provides a zero baseline
and its silhouette field is blank. Equal scores to 12 decimal places favor the
smaller count. If all candidates fail, every recommendation flag is zero.
Read the support counts alongside the score, particularly when a small cluster
accounts for a slight improvement. The recommendation describes separation
among the candidate patterns observed in this training sample. A biological
interpretation for the groups requires independent evidence.

## Regional ED and the highest-distance triplets

Both fit and apply report within-sample ED. Rank clusters by assigned read count
among those with at least the model’s minimum cluster support (default two).
Ties use numeric cluster ID. Compare the two most abundant supported clusters.
For each overlapping triplet of consecutive, fully contained reference CpGs,
count complete patterns separately in each assigned cluster. The default
`--min-depth 5` requires five complete reads in each cluster at that triplet.
Unassigned reads and partial triplets do not contribute. Flanks affect cluster
assignment in full-read mode. Only triplets fully inside the region enter ED.

* `region_ed.tsv` gives the two cluster IDs and sizes, eligible triplet count,
  median ED over all eligible triplets, and status. Missing estimates are NA.
* `unit_ed.tsv.gz` gives coordinates, both complete depths and ED for every eligible triplet.
* `top_units.tsv` ranks those same triplets by descending ED, with the smaller
  genomic start breaking a tie. Set `--top-units` to change the default ten.

## Comparing independently fitted clusters

```bash
methyldiver cluster compare --control A.bam --test B.bam --reference genome.fa \
  --regions-bed promoters.bed --output cluster_pairs
```

This fits the same loci independently in the two samples and saves the complete
fits in `control/` and `test/`. With `--clusters auto`, each sample selects its cluster count independently. `cluster_comparisons.tsv` is a long-form matrix of every supported cluster
pair, including the assigned read counts, number of triplets passing depth in
both clusters and their median ED. The eligible triplets can vary by pair. With
two clusters in A and three in B, there are six rows for that region. Swapping
samples transposes the matrix. Cluster IDs are local to their fit. Use
`cluster apply` when both samples need the same saved cluster definitions.

## Region-only fitting and assignment

With `--region-only`, each fully contained reference CpG contributes one feature, ordered by the forward
reference cytosine coordinate. A locus must contain at least three CpGs. Each
eligible primary molecule contributes one row per locus. Calls use the existing
alignment, strand and modification rules. The defaults are 5mC, confidence 0.8,
MAPQ 20 and base quality 10. Choose a single modification at fit time. Apply
inherits the settings and checks each local reference sequence digest, contig
length and CpG list.

Fit uses molecules with a confident call at every model CpG. It requires five
complete reads (`--min-complete-reads`) and two untied training reads per medoid
(`--min-cluster-reads`) by default. Use compact intervals because completeness
usually falls as the number of CpGs increases. The input cap is 100,000 fetched
alignments per locus (`--max-reads-per-region`).

The distance between two complete reads is the fraction of CpGs with opposite
states. Each medoid is an observed pattern. PAM medoid swaps minimize the
read-count-weighted sum of nearest distances until no single swap improves it.
The first seed is the most frequent pattern, each subsequent seed maximizes its distance
to the nearest existing seed. Frequency and lexical order resolve initialization ties.
Equal-cost improving swaps use the lexically smallest pair. This procedure
finds a local optimum. Sorted medoids receive stable IDs C1, C2 and so on.

A complete read is assigned to its unique nearest medoid. A tie for nearest
medoid remains unassigned and has margin zero. A partial or all-missing read has
blank distances. The margin is the absolute difference between the two smallest distances. A one-cluster fit has a blank margin.

## Region-only output files

| File | Contents |
| --- | --- |
| `cluster_selection.tsv` (automatic fit) | Per-candidate scores, support, fit status and the recommended count at each locus. |
| `model.json` (fit) | Versioned schema, settings, reference checks, fit status, CpG anchors and frozen medoids for every locus. |
| `assignments.tsv` | One row per eligible molecule per locus with read group, read ID, ordered call string, observed and model CpG counts, cluster, reason, distances to the medoids and margin. |
| `regions.tsv` | Training fit status, sample-specific alignment exclusions, eligible and complete read counts, support for each cluster, and unassigned counts. |
| `patterns.tsv` | Counts of complete ordered patterns. Three-CpG loci include all eight patterns, including zeros. Longer loci list observed patterns. |

The assignment denominator is all eligible primary molecules overlapping the locus.
Eligible equals complete + partial + all-missing and also equals the sum of all assigned cluster counts plus unassigned.
Unassigned equals ties + partial + all-missing + complete reads without a fitted
model. The fit status always refers to the training run. For example,
`no_coverage` means zero eligible training molecules. Compare fetched and
excluded counts to distinguish zero overlapping alignments from filtering.

## Reusing partial regional reads

`--partial-reuse regional` and `--partial-reuse flank` both select region-only fitting.
They allow a molecule with missing regional calls to join an existing cluster.
At least three distinct regional CpGs must be observed by default. They may
be anywhere in the interval. A medoid is
compatible when it agrees at **every observed position**. One compatible medoid
gives a regional-exact assignment. With a single fitted cluster, a partial read
remains unassigned. For a three-CpG locus, choosing a minimum of three leaves
no partial read eligible for rescue.

```bash
methyldiver cluster fit --partial-reuse flank --input training.bam \
  --reference genome.fa --regions-bed loci.bed --output reuse_fit
methyldiver cluster apply --input heldout.bam --reference genome.fa \
  --model reuse_fit/model.json --output reuse_heldout
```

In `flank` mode, only complete training molecules assigned to a unique regional
cluster contribute linked flank calls. The windows extend from the BED boundaries
and include only fully contained reference CpG dyads. Apply verifies both window
sequences and uses the saved zero/one counts and consensus for every cluster and
anchor. The following pilot settings can be adjusted during fit:

| Fit option | Default | Meaning |
| --- | ---: | --- |
| `--min-observed-cpgs` | 3 | Observed regional CpGs needed for partial assignment |
| `--flank-window` | 1000 | Maximum bases on each side of the BED |
| `--flank-min-depth` | 5 | Distinct linked molecules per cluster and flank site |
| `--flank-consensus` | 0.8 | Minimum agreeing fraction for a cluster's consensus |
| `--flank-min-sites` | 2 | Minimum informative flank CpGs per pairwise decision |

For each cluster pair, a flank site is informative when both consensus states
are supported and differ. Every observed informative site must agree with the
winner, which must beat every other regionally compatible candidate. If a
regionally excluded cluster beats all compatible candidates, the read receives
`conflicting_evidence`. A unique regional match can be accepted when the flank
provides no decisive conflict. Ties, inadequate overlap and mixed evidence are
reported. These rules govern post-fit read assignments. Medoids, selection of
the cluster count, minimum training support, complete-pattern counts and the
three MethylDiver metrics continue to use their original inputs.

In the opt-in tables, `assignments.tsv` preserves dots in `calls`. It records
`assignment_method`, `exact_candidate_count`, `exact_candidate_ids` and
`informative_flank_sites`. The JSON in `pairwise_flank_evidence` lists both
cluster IDs, the BED0 anchors supporting each side and the winner when decisive.
The site total counts distinct anchors across the evaluated pairs. Partial reads
have blank nearest-medoid distances and margins. Abstentions have a blank method.
`regions.tsv` gives, for each cluster, the number assigned by each method, plus
counts for each unassigned reason. Use `eligible` for assignment coverage,
`assigned_denominator` for each cluster's share of assigned molecules, and
`complete_assigned_denominator` for complete-only proportions. For the original
regional tables and complete-read assignments, use `--region-only`.
