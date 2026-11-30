# Reusable per-sample statistics

`stats` processes one indexed, coordinate-sorted modBAM and its matching indexed FASTA. Select `--regions-bed` or repeated `--region` intervals, or use the whole genome. Only reads with a confident call at every CpG of a unit contribute to its counts. CpGs are consecutive on the reference, with both bases of each dyad inside the selected interval.

```bash
methyldiver stats --input A.bam --reference genome.fa --regions-bed promoters.bed \
  --min-depth 5 --patterns 000,111 --output A_stats
```

`units.tsv.gz` has one row per eligible unit, sorted by chromosome name and genomic position. Its columns are region ID, chromosome, BED start and end, the ordered forward-C anchors, complete depth, β, H, and the counts `n_000` through `n_111` for N = 3. Zero-count patterns have explicit zeros. The default minimum depth is one. Set `--N` from 1 through 10. Set `--modification` to 5mC or 5hmC and run separate commands for separate targets. The defaults are call confidence 0.8, MAPQ 20, base quality 10 and eight worker processes.

Keep the adjacent `stats.json` with the table. It records settings, sample, reference sequences’ checksums, the unit-table checksum, reference-unit count and retained-unit count. Discovery matches tables by chromosome and all ordered anchors. Matching units must share the modification, N and the reference sequence on shared contigs. Complete-read depth can be raised when running discovery. A lower cutoff requires tables originally extracted at that lower depth.

## Find coexisting patterns

`--patterns 000,111` calculates the smaller of the two pattern frequencies at each eligible triplet. For example, 40% `000` and 30% `111` gives a unit score of 0.30. The region score is the median of these unit scores. Requested patterns must be distinct binary strings of length N. All requested patterns enter the minimum.

With a supplied BED or region, MethylDiver scores the original intervals. Genome-wide runs score nonoverlapping 5-kb windows and use fully contained units. `ranked_patterns.tsv` and `top_regions.bed` report up to `--top` regions (default 100) with a positive score and at least `--min-units` eligible units (default 30). Ties favor more eligible units and then genomic order. A single-sample pattern search and between-sample ED discovery answer different questions.
