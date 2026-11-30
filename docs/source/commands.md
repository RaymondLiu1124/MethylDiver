# Command reference

Help from MethylDiver **3.0.1**. Defaults appear in brackets.

## methyldiver

```text
Program: methyldiver (Methylation and epiallele diversity from long reads)
Version: 3.0.1

Usage: methyldiver <command> [options]

Commands:
  stats                             Write reusable single-sample CpG-unit counts, methylation and
                                    entropy.
  compare                           Compare methylation, entropy, and Epiallele distance between two
                                    samples.
  single                            Calculate methylation level and entropy for one sample.
  read                              View or export retained pattern tables as TSV or CSV.
  discover                          Rank genomic windows or BED regions by median Epiallele
                                    distance.
  cluster                           Fit read clusters, apply a saved model or compare independent
                                    fits.

General options:
  -h, --help                        show this help message and exit
  --version                         show program's version number and exit

Run 'methyldiver <command> --help' for command-specific options.
Values in brackets show defaults.
```

## methyldiver stats

```text
Usage: methyldiver stats [-h] --input BAM --reference FASTA --output DIR
                         [--regions-bed REGIONS_BED | --region REGION | --genome]
                         [--sample-label SAMPLE_LABEL] [--N K] [--modification {5mC,5hmC}]
                         [--call-threshold CALL_THRESHOLD] [--min-mapq MIN_MAPQ]
                         [--min-base-quality MIN_BASE_QUALITY] [--min-depth MIN_DEPTH]
                         [--threads THREADS] [--max-reads-per-region MAX_READS_PER_REGION]
                         [--max-pattern-evaluations MAX_PATTERN_EVALUATIONS] [--patterns PATTERNS]
                         [--min-units MIN_UNITS] [--top TOP]

General options:
  -h, --help                        show this help message and exit
  --input BAM
  --reference FASTA
  --output DIR
  --regions-bed REGIONS_BED         Nonoverlapping BED3/BED4 intervals.
  --region REGION                   BED0 CHROM:START-END, repeatable.
  --genome                          Analyze all BAM contigs [default without intervals].
  --sample-label SAMPLE_LABEL       Sample identifier [BAM stem].
  --N K                             Consecutive reference CpGs per unit, 1–10 [3].
  --modification {5mC,5hmC}         CpG modification [5mC].
  --call-threshold CALL_THRESHOLD   Binary call confidence [0.8].
  --min-mapq MIN_MAPQ               Minimum alignment quality [20].
  --min-base-quality MIN_BASE_QUALITY
                                    Minimum base quality [10].
  --min-depth MIN_DEPTH             Complete reads required per saved unit [1].
  --threads THREADS                 Worker processes [8].
  --max-reads-per-region MAX_READS_PER_REGION
                                    Maximum reads fetched per chunk [100000].
  --max-pattern-evaluations MAX_PATTERN_EVALUATIONS
                                    Maximum candidate calls per chunk [5000000].
  --patterns PATTERNS               Optional comma-separated patterns to rank by co-occurrence, e.g.
                                    000,111.
  --min-units MIN_UNITS             Eligible units per pattern-search region [30].
  --top TOP                         Maximum pattern-search regions to save [100].
```

## methyldiver discover

```text
Find high-ED genomic windows or BED regions from paired CpG-unit results.

Usage: methyldiver discover (--control STATS --test STATS | --input PATH) --output DIR [options]

Input/output options:
  --input PATH       Existing paired three_metrics.tsv or result directory.
  --control STATS    Control stats directory or units.tsv.gz.
  --test STATS       Test stats directory or units.tsv.gz, with --control.
  --min-depth INT    Minimum complete depth in each stats table [1].
  --output DIR       New discovery output directory (required).

Region ranking options:
  --window-size INT  Nonoverlapping genomic window size in bp; only fully contained CpG units are
                     used [5000].
  --regions-bed BED  Rank nonoverlapping BED3/4 regions instead of fixed windows; only fully
                     contained units are used [none].
  --min-units INT    Minimum saved CpG units per candidate window; not read depth [30].
  --min-ed FLOAT     Minimum median Epiallele distance, inclusive, 0-1 [0.5].
  --top INT          Maximum ranked regions exported to TSV and BED [100].

General options:
  -h, --help         show this help message and exit

Descriptive effect-size ranking, not a significance test. Depth can be filtered when comparing stats tables.
Defaults are shown in brackets.
```

## methyldiver cluster

```text
Usage: methyldiver cluster [-h] {fit,apply,compare} ...

Commands:
  fit                  Learn medoids independently in genome windows or BED intervals.
  apply                Assign reads to frozen regional medoids.
  compare              Compare every supported cluster pair between two independent fits.

General options:
  -h, --help           show this help message and exit
```

## methyldiver cluster fit

```text
Usage: methyldiver cluster fit [-h] --input INPUT [--sample-label SAMPLE_LABEL]
                               --reference REFERENCE --output OUTPUT [--min-depth MIN_DEPTH]
                               [--top-units TOP_UNITS] [--region-only | --full-read]
                               [--min-shared-cpgs N] [--partial-reuse {off,regional,flank}]
                               [--min-observed-cpgs MIN_OBSERVED_CPGS] [--flank-window FLANK_WINDOW]
                               [--flank-min-depth FLANK_MIN_DEPTH]
                               [--flank-consensus FLANK_CONSENSUS]
                               [--flank-min-sites FLANK_MIN_SITES] [--clusters K|auto]
                               [--max-clusters K] [--regions-bed REGIONS_BED | --window-size BP]
                               [--modification {5mC,5hmC}] [--call-threshold CALL_THRESHOLD]
                               [--min-mapq MIN_MAPQ] [--min-base-quality MIN_BASE_QUALITY]
                               [--min-complete-reads MIN_COMPLETE_READS]
                               [--min-cluster-reads MIN_CLUSTER_READS]
                               [--max-reads-per-region MAX_READS_PER_REGION]

General options:
  -h, --help                        show this help message and exit
  --input INPUT                     Indexed coordinate-sorted modBAM.
  --sample-label SAMPLE_LABEL       Sample identifier [input filename without .bam].
  --reference REFERENCE             Matching indexed FASTA.
  --output OUTPUT                   New output directory.
  --min-depth MIN_DEPTH             Minimum complete reads in each cluster per regional triplet for
                                    ED [5].
  --top-units TOP_UNITS             Highest-ED triplets per within-sample region [10].
  --region-only                     Fit clusters using only CpGs fully inside each selected
                                    interval.
  --full-read                       Use shared CpGs across each aligned read, including its flanks
                                    [default].
  --min-shared-cpgs N               Minimum jointly confident reference CpGs per full-read
                                    comparison [3].
  --partial-reuse {off,regional,flank}
                                    Choose regional or flank to fit region-only clusters and reuse
                                    partial reads [off].
  --min-observed-cpgs MIN_OBSERVED_CPGS
                                    Minimum observed regional CpGs [3].
  --flank-window FLANK_WINDOW       Flank window on each side in bp [1000].
  --flank-min-depth FLANK_MIN_DEPTH
                                    Minimum linked reads per cluster and site [5].
  --flank-consensus FLANK_CONSENSUS
                                    Minimum agreeing fraction for a flank consensus (>0.5 to 1)
                                    [0.8].
  --flank-min-sites FLANK_MIN_SITES
                                    Minimum unanimous informative sites per cluster pair [2].
  --clusters K|auto                 Cluster count [2]. Use auto to test multiple counts per locus.
                                    This can take substantially longer.
  --max-clusters K                  Largest count tested with --clusters auto [6].
  --regions-bed REGIONS_BED         Analyze only the supplied nonoverlapping BED3/BED4 loci.
  --window-size BP                  Genome-wide window size when no BED is supplied [5000 bp].
  --modification {5mC,5hmC}         Selected CpG modification [5mC].
  --call-threshold CALL_THRESHOLD   Binary-call confidence (0.5, 1] [0.8].
  --min-mapq MIN_MAPQ               Minimum mapping quality (0–254) [20].
  --min-base-quality MIN_BASE_QUALITY
                                    Minimum base quality (0–254) [10].
  --min-complete-reads, --min-training-reads MIN_COMPLETE_READS
                                    Minimum training reads per locus (complete in regional mode,
                                    usable in full-read mode) [5].
  --min-cluster-reads MIN_CLUSTER_READS
                                    Minimum uniquely assigned training molecules per medoid [2].
  --max-reads-per-region MAX_READS_PER_REGION
                                    Maximum alignments fetched per locus [100000].
```

## methyldiver cluster apply

```text
Usage: methyldiver cluster apply [-h] --input INPUT [--sample-label SAMPLE_LABEL]
                                 --reference REFERENCE --output OUTPUT [--min-depth MIN_DEPTH]
                                 [--top-units TOP_UNITS] --model MODEL

General options:
  -h, --help                   show this help message and exit
  --input INPUT                Indexed coordinate-sorted modBAM.
  --sample-label SAMPLE_LABEL  Sample identifier [input filename without .bam].
  --reference REFERENCE        Matching indexed FASTA.
  --output OUTPUT              New output directory.
  --min-depth MIN_DEPTH        Minimum complete reads in each cluster per regional triplet for ED
                               [5].
  --top-units TOP_UNITS        Highest-ED triplets per within-sample region [10].
  --model MODEL                model.json from cluster fit.
```

## methyldiver cluster compare

```text
Usage: methyldiver cluster compare [-h] --control CONTROL --test TEST
                                   [--control-label CONTROL_LABEL] [--test-label TEST_LABEL]
                                   --reference REFERENCE --output OUTPUT [--min-depth MIN_DEPTH]
                                   [--top-units TOP_UNITS] [--region-only | --full-read]
                                   [--min-shared-cpgs N] [--partial-reuse {off,regional,flank}]
                                   [--min-observed-cpgs MIN_OBSERVED_CPGS]
                                   [--flank-window FLANK_WINDOW] [--flank-min-depth FLANK_MIN_DEPTH]
                                   [--flank-consensus FLANK_CONSENSUS]
                                   [--flank-min-sites FLANK_MIN_SITES] [--clusters K|auto]
                                   [--max-clusters K] [--regions-bed REGIONS_BED | --window-size BP]
                                   [--modification {5mC,5hmC}] [--call-threshold CALL_THRESHOLD]
                                   [--min-mapq MIN_MAPQ] [--min-base-quality MIN_BASE_QUALITY]
                                   [--min-complete-reads MIN_COMPLETE_READS]
                                   [--min-cluster-reads MIN_CLUSTER_READS]
                                   [--max-reads-per-region MAX_READS_PER_REGION]

General options:
  -h, --help                        show this help message and exit
  --control CONTROL                 First indexed modBAM.
  --test TEST                       Second indexed modBAM.
  --control-label CONTROL_LABEL     First sample label [control].
  --test-label TEST_LABEL           Second sample label [test].
  --reference REFERENCE             Matching indexed FASTA.
  --output OUTPUT                   New output directory.
  --min-depth MIN_DEPTH             Minimum complete reads in each cluster per regional triplet for
                                    ED [5].
  --top-units TOP_UNITS             Highest-ED triplets per within-sample region [10].
  --region-only                     Fit clusters using only CpGs fully inside each selected
                                    interval.
  --full-read                       Use shared CpGs across each aligned read, including its flanks
                                    [default].
  --min-shared-cpgs N               Minimum jointly confident reference CpGs per full-read
                                    comparison [3].
  --partial-reuse {off,regional,flank}
                                    Choose regional or flank to fit region-only clusters and reuse
                                    partial reads [off].
  --min-observed-cpgs MIN_OBSERVED_CPGS
                                    Minimum observed regional CpGs [3].
  --flank-window FLANK_WINDOW       Flank window on each side in bp [1000].
  --flank-min-depth FLANK_MIN_DEPTH
                                    Minimum linked reads per cluster and site [5].
  --flank-consensus FLANK_CONSENSUS
                                    Minimum agreeing fraction for a flank consensus (>0.5 to 1)
                                    [0.8].
  --flank-min-sites FLANK_MIN_SITES
                                    Minimum unanimous informative sites per cluster pair [2].
  --clusters K|auto                 Cluster count [2]. Use auto to test multiple counts per locus.
                                    This can take substantially longer.
  --max-clusters K                  Largest count tested with --clusters auto [6].
  --regions-bed REGIONS_BED         Analyze only the supplied nonoverlapping BED3/BED4 loci.
  --window-size BP                  Genome-wide window size when no BED is supplied [5000 bp].
  --modification {5mC,5hmC}         Selected CpG modification [5mC].
  --call-threshold CALL_THRESHOLD   Binary-call confidence (0.5, 1] [0.8].
  --min-mapq MIN_MAPQ               Minimum mapping quality (0–254) [20].
  --min-base-quality MIN_BASE_QUALITY
                                    Minimum base quality (0–254) [10].
  --min-complete-reads, --min-training-reads MIN_COMPLETE_READS
                                    Minimum training reads per locus (complete in regional mode,
                                    usable in full-read mode) [5].
  --min-cluster-reads MIN_CLUSTER_READS
                                    Minimum uniquely assigned training molecules per medoid [2].
  --max-reads-per-region MAX_READS_PER_REGION
                                    Maximum alignments fetched per locus [100000].
```

## methyldiver compare

```text
Compare methylation level, entropy, and Epiallele distance between two samples.

Usage: methyldiver compare [options] --control BAM --test BAM --reference FASTA --output DIR

Input files (required):
  --control BAM                  Indexed control modBAM.
  --test BAM                     Indexed test modBAM.
  --reference FASTA              Matching reference FASTA with .fai index.

Region selection (choose one):
  --genome                       All BAM reference contigs; requires the [genome] extra [off].
  --region CHR:START-END         0-based, end-exclusive interval; repeat for separate regions
                                 [unset].
  --regions-bed FILE             Nonoverlapping BED3/BED4 intervals; 0-based, end-exclusive [unset].

Analysis options:
  --modification STR             CpG target: 5mC, 5hmC, or 5mC,5hmC for separate results [5mC].
  --N INT                        Consecutive CpGs per unit, 1–10 [3].
  --call-threshold FLOAT         Binary-call confidence, greater than 0.5 and at most 1 [0.8].
  --min-mapq INT                 Minimum read mapping quality, 0–254; MAPQ 255 is excluded [20].
  --min-base-quality INT         Minimum CpG-call base quality, 0–254; missing qualities excluded
                                 [10].
  --min-depth INT                Minimum complete-read depth in BOTH samples to include a unit in
                                 the metric TSV [1].

Output options:
  --output DIR                   New output directory (required; must not exist).
  --control-label STR            Control label in three_metrics.tsv [control].
  --test-label STR               Test label in three_metrics.tsv [test].

Processing options (genome or selected regions):
  --resume-from [DIR]            Reuse verified chunks from DIR [off]. With no DIR, use
                                 OUTPUT.checkpoint.
  --threads INT                  Worker processes for genome, BED, or region chunks [8].
  --chunk-units INT              Requested units per chunk; reduced for large N; boundary units
                                 preserved [10000].
  --chunk-manifests BOOL         Save per-chunk metadata as .json.gz; False omits it [False].
  --keep-patterns BOOL           Keep complete_patterns/ and incomplete_patterns/; False removes
                                 them after TSV export [False].

Batch sizing and resource limits:
  --max-total-bases INT          Selected-region span target per batch; larger requests split
                                 automatically; a single sparse unit may exceed it [100000].
  --max-reads-per-region INT     Fetched reads before filtering, per sample per region/chunk
                                 [100000].
  --max-pattern-evaluations INT  Candidate read/unit patterns per sample per region/chunk [5000000].

General options:
  -h, --help                     show this help message and exit

Defaults are shown in brackets. BOOL accepts True/False or T/F.
Only complete read patterns contribute to metric estimates.
```

## methyldiver single

```text
Calculate methylation level and entropy for one sample.

Usage: methyldiver single [options] --input BAM --reference FASTA --output DIR

Input files (required):
  --input BAM                    Indexed sample modBAM.
  --reference FASTA              Matching reference FASTA with .fai index.

Region selection (choose one):
  --genome                       All BAM reference contigs; requires the [genome] extra [off].
  --region CHR:START-END         0-based, end-exclusive interval; repeat for separate regions
                                 [unset].
  --regions-bed FILE             Nonoverlapping BED3/BED4 intervals; 0-based, end-exclusive [unset].

Analysis options:
  --modification STR             CpG target: 5mC, 5hmC, or 5mC,5hmC for separate results [5mC].
  --N INT                        Consecutive CpGs per unit, 1–10 [3].
  --call-threshold FLOAT         Binary-call confidence, greater than 0.5 and at most 1 [0.8].
  --min-mapq INT                 Minimum read mapping quality, 0–254; MAPQ 255 is excluded [20].
  --min-base-quality INT         Minimum CpG-call base quality, 0–254; missing qualities excluded
                                 [10].
  --min-depth INT                Minimum complete-read depth in the sample to include a unit in the
                                 metric TSV [1].

Output options:
  --output DIR                   New output directory (required; must not exist).
  --sample-label STR             Sample label in two_metrics.tsv [sample].

Processing options (genome or selected regions):
  --resume-from [DIR]            Reuse verified chunks from DIR [off]. With no DIR, use
                                 OUTPUT.checkpoint.
  --threads INT                  Worker processes for genome, BED, or region chunks [8].
  --chunk-units INT              Requested units per chunk; reduced for large N; boundary units
                                 preserved [10000].
  --chunk-manifests BOOL         Save per-chunk metadata as .json.gz; False omits it [False].
  --keep-patterns BOOL           Keep complete_patterns/ and incomplete_patterns/; False removes
                                 them after TSV export [False].

Batch sizing and resource limits:
  --max-total-bases INT          Selected-region span target per batch; larger requests split
                                 automatically; a single sparse unit may exceed it [100000].
  --max-reads-per-region INT     Fetched reads before filtering, per sample per region/chunk
                                 [100000].
  --max-pattern-evaluations INT  Candidate read/unit patterns per sample per region/chunk [5000000].

General options:
  -h, --help                     show this help message and exit

Defaults are shown in brackets. BOOL accepts True/False or T/F.
Only complete read patterns contribute to metric estimates.
```

## methyldiver read

```text
View or export retained MethylDiver pattern tables.

Usage: methyldiver read [options] --input PATH

Input/output options:
  --input PATH         complete_patterns/, incomplete_patterns/, or one .parquet file (required).
  --output FILE        New output file; .csv selects CSV [stdout].
  --format STR         csv or tsv [.csv output: csv; otherwise: tsv].

Selection options:
  --limit INT          Maximum matching rows to display/export [20].
  --all                Export all matching rows, streamed in batches [off; limit: 20].
  --chrom STR          Exact chromosome/contig name [all].
  --sample STR         Incomplete-pattern role: control, test, or sample [all].
  --pattern STR        Exact incomplete pattern, e.g. '1.0'; dot means missing [all].
  --metrics-only       Plotting columns only (7 single, 12 paired); require complete metrics and the
                       stored depth flag [off: all columns and rows].

Sample labels (with --metrics-only):
  --control-label STR  Paired control label [saved label, or control].
  --test-label STR     Paired test label [saved label, or test].
  --sample-label STR   Single-sample label [saved label, or sample].

General options:
  -h, --help           show this help message and exit

Defaults are shown in brackets. Parquet input requires the [genome] extra.
```
