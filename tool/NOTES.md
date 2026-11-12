# Coverlace

A metagenome binner for co-assemblies. Pure numpy/scipy plus one small
hand-written C library (`bincore.c`, built by `build.sh` into
`libbincore.so`, loaded with `ctypes`). No GPU, no third-party binning code.

```
binner/run.sh <contigs.fna> <depth.tsv> <bams_dir|-> <out.tsv> <threads>
```

The BAMs are not read: everything the binner needs about coverage is already
in `depth.tsv` (per-sample mean depth and per-sample depth variance). The
manifest argument is accepted and ignored, so `-` works too.

## Idea in one paragraph

Both signals used here are noisy in a way that depends on contig length and
on coverage depth, and the amount of noise is *knowable*. So instead of
inventing an arbitrary distance and an arbitrary cutoff, Coverlace builds a
distance that is normalised by the expected noise of the two things being
compared: a pair of contigs from one genome scores about 1.0 whatever their
lengths or depths are, and a cutoff near 1 therefore means "as similar as two
pieces of the same genome should be". The same normalised statistic is then
reused for three different decisions — growing a cluster, merging two
clusters, and bisecting one cluster — which is what keeps those decisions
consistent with each other.

## Features

**Composition.** Canonical tetranucleotide counts (136 dimensions after
folding reverse complements) are counted directly out of the mmapped FASTA
buffer in C, multithreaded over contigs; runs of `N`/IUPAC codes break the
k-mer window, newlines do not. Counts are turned into frequencies, each of
the 136 columns is standardised, and a PCA fitted on up to 150 k core contigs
projects them onto the leading 40 components with whitening (each component
scaled to unit variance over the dataset). 40 components keep essentially all
of the between-genome structure while dropping the lowest-variance half of
the spectrum, which is mostly counting noise.

**Composition noise, calibrated on the data.** The count noise of a contig's
TNF vector falls like 1/length, with a constant that depends on the dataset's
own composition spectrum. Coverlace measures it instead of assuming it: it
takes up to 15 000 long contigs (>= 6 kb), splits each one in half, computes
the TNF vector of both halves, and takes the median of
`||z1 - z2||^2 / (1/L1 + 1/L2)`. Two halves of one contig are by construction
the same genome, so this is a direct read-out of the sampling noise, in the
same whitened units the clustering uses. The fitted slope becomes the
length-dependent variance term `nu_i = slope/(npc * L_i)`; a floor
`tnf_floor = 0.09` per dimension is added for the real compositional
heterogeneity inside a genome (rRNA operons, prophages, GC skew), which is
what stops long contigs of one genome from looking like separate species.

**Coverage.** For each sample, mean depth is divided by the length-weighted
mean depth of that sample (removing library-size differences) and turned into
`y = log(depth_norm + 0.02)`. The variance of that log-depth is modelled per
contig and per sample from the depth table's own variance column,
`w = c * (V + D + 0.1*mean) / (L * (D+eps)^2) + b` with `c = 150` (read-length
scale autocorrelation of per-base depth) and `b = 0.03` (intra-genome
biological spread). This is the part that makes low-coverage and zero-coverage
contigs behave: a contig with no reads gets a huge `w` in that sample and so
contributes almost nothing to the coverage distance, rather than pretending to
match every other empty contig. Contigs absent from the depth table get
`w = 1000` in every sample and are binned on composition alone.

## Distance

For a contig `i` and a profile (another contig, or a cluster) `p`:

```
Ztnf = ||t_i - t_p||^2 / (npc * (nu_i + nu_p))
Zabd = mean_over_samples( (y_i,s - y_p,s)^2 / (w_i,s + w_p,s) )
D    = wt * Ztnf + wa * Zabd
```

Both terms are mean-normalised chi-square-like statistics: expectation ~1 for
a same-genome pair. `wa = 0.62` with two or more samples, `0.40` with a
single sample, `0` when the depth table carries no sample columns. Cluster
profiles use length-weighted TNF means and precision-weighted log-depth
means, with the profile's own uncertainty (`slope/(npc*bp)`, `1/sum(1/w)`)
in place of a single contig's. The kernels for "one profile against all
contigs", "all contigs against K profiles" (keeping best and second best)
and "K profiles against each other" live in C and are threaded over contigs.

## Clustering

Contigs >= 2 kb are the *core* set used to form clusters (relaxed to 1 kb if
that would leave less than 30 % of the assembly's bases); contigs >= 500 bp
are eligible for the output. Completeness is scored over every unambiguous
contig of a genome, short ones included, so short contigs are offered to the
bins — but only through the noise-normalised distance and the ambiguity rule,
which is what stops them from being dumped into whichever bin they happen to
be marginally closest to.

1. **Greedy growing.** Take the longest unassigned core contig as a seed,
   collect everything within `D < theta` (1.0 with several samples, 0.75 with
   one), recompute the profile from those members, repeat four times, freeze
   the cluster, remove its members, continue. Active arrays are compacted
   whenever a third of them is stale, so the cost is roughly
   `O(K * n_remaining * dims)` and stays linear in practice.
2. **Clusters below 40 kb are dropped from the profile set** so that
   fragments cannot steal contigs in the next step.
3. **Polish (4 rounds).** Every output-eligible contig — including the short
   ones that never took part in growing — is assigned to its nearest profile,
   subject to `D < 1.6` and an ambiguity rule `D_best <= 0.92 * D_second`.
   Profiles are rebuilt after each round. This is k-means-like, with outlier
   rejection, and it repairs the order-dependence of greedy growing. The
   ambiguity rule is what keeps short, weakly-informative contigs out of a
   bin they only marginally prefer; loosening it from 0.6 to 0.92 was the
   single largest quality gain in development, because bins must be > 90 %
   complete to count and over-cautious rejection costs completeness.
4. **Merging (after the first 3 polish rounds; 2 with a single sample).**
   Profiles are recomputed with
   their uncertainty widened by one unit of intra-genome scatter
   (`merge_spread = 1`), the full K x K distance matrix is computed, and
   *mutually nearest* pairs closer than `theta_merge = 1.0` are merged. The
   widened uncertainty makes this an explicit "are these two clusters the
   same genome?" test rather than a free parameter. Only mutual nearest
   neighbours are merged, one level per round, which is what prevents the
   single-linkage chain collapse that a naive threshold merge produces (an
   early version collapsed a 200-genome set into one bin).
5. **Splitting (2 rounds).** Every bin is bisected: the two most distant
   members seed a 2-means in the same calibrated distance, six iterations,
   and the split is kept only if the two halves are further apart than
   `theta_split = 1.2` under the same widened-uncertainty test, and both
   halves are at least 60 kb. This is the counterpart of the merge test and
   it recovers genomes that greedy growing fused. Because splitting runs
   after all merging, the two cannot oscillate.
6. **Output.** Bins with at least 120 kb are written as `contig<TAB>bin_k`.
   If no bin reaches that size, every non-empty bin is written instead, and a
   degenerate input falls back to a single bin — the output table is never
   empty.

Unbinned contigs are allowed and are left out of the table.

### Contig length handling

Length enters in four places: only contigs >= 2 kb form clusters; every
distance is normalised by a per-contig noise term proportional to 1/length
(composition) and 1/(length x depth) (coverage), so a 1.2 kb contig is
compared loosely and a 200 kb contig strictly; cluster profiles are
length-weighted for composition and precision-weighted for coverage;
and bins are size-filtered by summed length, not by contig count.

### Single-sample input

With one BAM the coverage term is a single scalar comparison, so composition
has to carry more of the load: the coverage weight drops to 0.40 and the
growing radius tightens to 0.75 (fewer, cleaner seeds — with one sample the
dominant error mode is fusing two genomes that happen to share a depth, and a
tighter radius plus the split pass costs less than it gains). Nothing else
changes, and a depth table with no sample columns at all still runs, on
composition only.

## Performance

Measured in this development session, 8 threads, no GPU:

| dataset | contigs | bases | wall | peak RSS |
|---|---|---|---|---|
| `dev/mini` | 187 | 9.7 Mb | 0.9 s | 0.2 GB |
| synthetic, 200 genomes, 5 samples | 27 k | 240 Mb | 4 s | 0.5 GB |
| synthetic, 1000 genomes, 6 samples | 505 k | 4.4 Gb | 28 s | 5.8 GB |

(4.4 Gb, warm page cache; 70 s on the first, cold-cache run, where reading
the assembly off the shared filesystem dominates.) TNF counting of 4.4 Gb
takes about 1 s wall on 8 threads; the whole clustering — 1473 raw clusters
through 4 polish + 3 merge + 2 split rounds down to 990 bins — takes about
20 s. Peak RSS is dominated by the mmapped assembly, so it tracks assembly
size; the record-start scan is chunked to keep it near 1.3x the file size.
Guard rails `max_clusters = 60000` and `max_profiles = 24000` bound the cost
of the later steps if an assembly ever produces pathologically many seeds.

## Local measurements

`dev/mini` (6 genomes, 4 samples): 6/6 high-quality bins, 0 chimeric,
hq_bins_per_genome 1.000, ari_bp 0.9998. Each of the four single-sample
ablations of `dev/mini` also gives 6/6.

Because only one small real development set is available, the parameters
above were cross-checked on synthetic co-assemblies built by
`../gen.py` (not part of the tool): per-genome 4-mer distributions with
intra-genome drift, 15 % near-identical strain pairs, lognormal per-sample
abundances with dropouts, per-genome fragmentation, Poisson depth sampling.
On those: 60 genomes / 5 samples 60/60 HQ; 200 genomes / 5 samples 189/200;
1000 genomes / 6 samples / 4.4 Gb 888/1000 HQ with 27 chimeric bins,
7.5 % pooled missing, 16 % pooled overshoot. The single-sample versions of
the synthetic sets are much harder (0.44-0.55 HQ/genome) because 15 % of
their genomes are strain pairs with essentially identical composition, which
one depth column often cannot separate; the real single-sample ablations of
`dev/mini`, which has one same-species pair out of six genomes, all come out
at 6/6. Synthetic numbers were used only to check scaling and
the direction of a parameter change; anything that disagreed with `dev/mini`
was decided by `dev/mini` (for example the composition floor `tnf_floor`,
which synthetic data wants far too small because simulated genomes are more
homogeneous than real ones).

## Tunables

Every parameter in the `P` dict at the top of `coverlace.py` can be
overridden by an environment variable (`CL_THETA`, `CL_MARGIN`,
`CL_TNF_FLOOR`, ...) — used for the development sweeps, not needed at run
time.

## Commands run during development

```sh
sh binner/build.sh
./binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("out.tsv"), dev, None))
PY

# single-sample ablations built from mini's depth table, then scored the same way
./binner/run.sh ../dev/mini/contigs.fna mini_s0.depth.tsv - o1.tsv 8

# synthetic cross-checks and parameter sweeps (local only)
python -I gen.py syn200b 200 5 11 0.3
python -I gen.py synbig 1000 6 23 1.1
GRID="CL_THETA_SPLIT=1.1,1.3,1.7" python -I sweep.py syn60b syn200b
/usr/bin/time -v ./binner/run.sh synbig/contigs.fna synbig/depth.tsv synbig/bams big.tsv 8
```

## References consulted

From memory of the literature, not from any source tree: MetaBAT2 (Kang et
al. 2019) for the idea of a probabilistic composition+abundance distance with
length-dependent noise; VAMB (Nissen et al. 2021) for iterative medoid-style
cluster extraction and for normalising depth across samples; CONCOCT
(Alneberg et al. 2014) for PCA on standardised tetranucleotide frequencies.
No binner source code, binary or library was read, called, linked or copied;
all features, statistics, kernels and clustering logic here are written from
scratch.
