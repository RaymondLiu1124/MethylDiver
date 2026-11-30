# MethylDiver

MethylDiver measures methylation level (β), normalized epiallele entropy (H), and epiallele distance (ED) from CpG patterns observed on individual long reads.

**Version 3.0.1** · **Python 3.10+** · [Documentation](docs/README.md) · [Release notes](CHANGELOG.md)

## Installation

```bash
git clone --branch v3.0.1 https://github.com/RaymondLiu1124/MethylDiver.git
cd MethylDiver
python3 -m venv .venv
source .venv/bin/activate
python -m pip install '.[genome]'
methyldiver --version
```

The commands below run from the repository root using the bundled **COLO829BL and COLO829 HOXC13;HOXC13-AS promoter** data. Set this path once. Each output directory must be new.

```bash
data=examples/colo829_promoter/inputs
```

## One sample

**Measure the CpG units.** For each unit, `stats` writes the coordinates, complete-read depth, methylation, entropy, and counts for every epiallele to `units.tsv.gz`. With the default three consecutive CpGs, there are eight patterns, from `000` to `111`. This example requires five complete reads per unit.

```bash
methyldiver stats --input "$data/COLO829BL_1.bam" --reference "$data/chr12.fa.gz" \
  --regions-bed "$data/promoter.bed" --min-depth 5 --output BL_stats
```

To find regions where fully unmodified and fully modified triplets coexist, add `--patterns 000,111` to the stats command. This also produces `ranked_patterns.tsv` and `top_regions.bed`. Keep `stats.json` with the unit table for later comparisons.

**Group individual reads.** Fit one model per supplied region. This uses the original BAM to preserve the CpGs observed together on each read.

```bash
methyldiver cluster fit --input "$data/COLO829BL_1.bam" --reference "$data/chr12.fa.gz" \
  --regions-bed "$data/promoter.bed" --output BL_clusters
```

`assignments.tsv` gives each read’s cluster or reason for abstention. `region_ed.tsv` gives the median triplet ED between the two largest supported clusters. `unit_ed.tsv.gz` contains every eligible triplet for that comparison, and `top_units.tsv` lists up to ten per region. MethylDiver fits two clusters per region by default. Use `--clusters auto` to test one through six clusters at each region. Testing multiple counts can take substantially longer on genome-wide data.

## Two samples

**Find regions with different epiallele compositions.** Create the first sample’s `BL_stats` table using the one-sample command above, then generate the second table and compare them.

```bash
methyldiver stats --input "$data/COLO829_1.bam" --reference "$data/chr12.fa.gz" \
  --regions-bed "$data/promoter.bed" --min-depth 5 --output tumor_stats

methyldiver discover --control BL_stats --test tumor_stats \
  --regions-bed "$data/promoter.bed" --output promoter_discovery
```

`three_metrics.tsv` gives ED, Δβ, and ΔH for matched units. The deltas are test minus control. `ranked_regions.tsv` ranks qualifying promoters by median unit ED, and `top_regions.bed` contains their intervals. In the bundled example, **191 matched triplets** give a **median ED of 0.624**.

**Compare independently fitted read groups.** By default, each sample is fitted with two clusters. Add `--clusters auto` if the number of groups may differ between samples. The output `cluster_comparisons.tsv` contains one row per supported cross-sample cluster pair at each region. Two supported clusters in each sample give four comparisons.

```bash
methyldiver cluster compare --control "$data/COLO829BL_1.bam" --test "$data/COLO829_1.bam" \
  --reference "$data/chr12.fa.gz" --regions-bed "$data/promoter.bed" --output between_clusters
```

**Assign new reads to an existing model.** Use `apply` when the goal is to reuse the first sample’s cluster definitions. It takes the model from the one-sample fit.

```bash
methyldiver cluster apply --input "$data/COLO829_1.bam" --reference "$data/chr12.fa.gz" \
  --model BL_clusters/model.json --output tumor_on_BL_model
```

## Using your own data

Supply a coordinate-sorted, indexed modBAM and its matching indexed FASTA. The default modification is 5mC at reference CpGs. Use `--modification 5hmC` for 5hmC. BED coordinates are zero-based and end-exclusive. With whole-genome inputs, omitting the BED runs `stats` genome-wide and uses nonoverlapping 5-kb windows for discovery or clustering. Clustering uses confident CpGs along the aligned read, including flanks. Regional ED uses only complete triplets fully inside the interval.

The original `single`, `compare`, and `read` commands remain available for direct BAM analysis and retained Parquet results. [Command reference](docs/source/commands.md) · [Clustering guide](docs/source/cluster.md) · [COLO829 example and expected results](examples/colo829_promoter/README.md)

## License

The software and documentation use the [MIT License](LICENSE). The bundled public example data retain their [source terms](NOTICE).
