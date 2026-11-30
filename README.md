# Heliconius population-genomic analyses

This repository contains shared genomic-data processing and analyses of
Heliconius population history, wing-pattern convergence, speciation, and
introgression. The focal datasets comprise _H. melpomene_, _H. erato_, and their
related species.

The [sample metadata](metadata/) list the study samples. See the manuscript's
Data Availability statement for sequence accessions. Use the archived cohort
and locus manifests to select the exact inputs for each analysis.

## Shared processing

Scripts are in [`GenotypingAndFileProcessing/`](GenotypingAndFileProcessing/).

| Script | Purpose | Stages |
| --- | --- | --- |
| `read_processing.sh` | Read trimming, alignment, and duplicate marking | `trim`, `align`, `mark_duplicates` |
| `genotyping.sh` | Per-sample GVCFs, GenomicsDB import, and joint genotyping | `call_gvcfs`, `import_gvcfs`, `joint_genotype` |
| `sample_qc.sh` | Mitochondrial assembly and BLAST screening; KING relatedness estimates | `assemble_mitochondria`, `build_blast_database`, `screen_mitochondria`, `relatedness` |
| `accessible_genome.sh` | Depth, soft-clipping, and repeat masks | `depth`, `soft_clipping`, `repeats` |
| `variant_filtering.sh` | Variant-class splitting and high-confidence filtering | `split_classes`, `snps`, `indels`, `invariant` |
| `prepare_structure_data.sh` | PLINK conversion, filtering, LD control, and labelled EIGENSTRAT files | `vcf_to_plink`, `numeric_contigs`, `site_filters`, `ld_control`, `eigenstrat`, `population_labels` |
| `ancestral_alleles.sh` | Outgroup genotyping and allele polarization | `genotype_outgroups`, `polarize` |
| `bpp_loci.py` | CDS/non-CDS locus extraction, BPP conversion, and locus summaries | `cds`, `ncds`, `both` |

<details>
<summary>Reproduce shared processing</summary>

Each staged shell script accepts a stage name or `all` (the default).

```bash
bash GenotypingAndFileProcessing/read_processing.sh all
bash GenotypingAndFileProcessing/prepare_structure_data.sh ld_control
python3 GenotypingAndFileProcessing/bpp_loci.py both
python3 GenotypingAndFileProcessing/bpp_loci.py ncds --convert-only
```

Stages can be rerun independently when their inputs already exist. Generated
outputs are connected through the settings block; supplied intermediate inputs
must also be configured. In particular, accessible-genome processing requires
the 1-kb soft-clipping windows and the combined depth/soft-clipping inaccessible
BED supplied to repeat-mask merging. Sample QC produces screening results;
curated sample lists determine subsequent inclusion.

`prepare_structure_data.sh` generates missingness/MAF panels and both physical
thinning and LD pruning. `FILTERED_PREFIX` and `PCA_PLINK_PREFIX` select the panel
passed downstream. Population labels replace the third column of the generated
EIGENSTRAT `.ind` file. Original input datasets are not modified.

`bpp_loci.py` writes class-specific VCF and BPP directories under `cds/` and
`ncds/`. Each BPP directory contains `locus_summary.tsv`. Set BPP model scripts'
raw-locus roots to the appropriate class directory. Polarization produces a
binary PLINK dataset without an additional `.raw` export.

</details>

## Population history and wing-pattern convergence

Scripts are in [`DivergentHistoriesUnderlieWingConvergence/`](DivergentHistoriesUnderlieWingConvergence/).

| Script | Purpose | Invocation arguments |
| --- | --- | --- |
| `population_structure.sh` | PCA, projection PCA, ADMIXTURE, and genome-wide FST | `pca`, `projection`, `admixture`, `fst`, or `all` |
| `range_expansion.sh` | Coordinate preparation and pairwise psi | `coordinates`, `psi`, or `all` |
| `f_statistics.R` | Precompute f2 blocks with admixtools | None |
| `mitochondrial_tree.sh` | MAFFT alignment, trimAl trimming, and IQ-TREE inference | `align`, `trim`, `tree`, or `all` |
| `bpp_topology.sh` | Big-tree BPP locus blocks and A01 control files | `erato` or `melpomene` |
| `bpp_pairwise.sh` | Pairwise MSC-I/MSC-M inputs and control files | `msci` or `mscm`, then species |
| `summarize_topologies.py` | MAP-tree summaries and posterior-tree sampling | `map`, `sample`, or `all` |
| `summarize_pairwise.py` | Chain estimates and replicate summaries | `msci` or `mscm` |

<details>
<summary>Reproduce population-history analyses</summary>

```bash
bash DivergentHistoriesUnderlieWingConvergence/bpp_topology.sh erato
bash DivergentHistoriesUnderlieWingConvergence/bpp_pairwise.sh msci melpomene
python3 DivergentHistoriesUnderlieWingConvergence/summarize_pairwise.py msci
Rscript --vanilla DivergentHistoriesUnderlieWingConvergence/f_statistics.R
```

Species-specific BPP settings are collected in each model script. MSC-I and
MSC-M retain their distinct priors, locus-acceptance rules, and replicate-file
layouts. Input preparation writes BPP control files; it does not launch BPP.
Run BPP from each control file's directory, for example:

```bash
bpp --no-pin --cfile control_file.ctl
```

The pairwise summary script writes `<model>_estimates.tsv` and
`<model>_summary.tsv`. It retains chain-mean averaging within replicates and
median/minimum/maximum aggregation across replicates. Set the species label and,
for MSC-I, the pair-metadata input before running it.

</details>

### Color-pattern loci and genealogies

| Panels | Scripts | Analysis output |
| --- | --- | --- |
| Fig. 3A,D and Supplementary Fig. 9 | `local_pca.R` | MDS coordinates from local PCA in 1,000-SNP windows |
| Fig. 3B,C,E,F | `prepare_population_nj.py`, `population_nj.R` | Population allele counts, Edwards-distance NJ trees, and 100 delete-block support replicates |
| Supplementary Figs. 10–17 | `haplotype_fasta.py` | Phased haplotype alignments for IQ-TREE and a site-to-column map |
| Supplementary Fig. 19A,D | `locus_alleles.py` | Diagnostic SNP and indel dosages |
| Fig. 4A and Supplementary Figs. 19B,C and 20 | `arg_to_tskit.py` | Tree sequences and sample-to-node map from SINGER |
| Fig. 4A and Supplementary Fig. 20C–E | `arg_timing.py` | Span-weighted TMRCA and within-group mean pairwise coalescence |
| Supplementary Fig. 19B,C | `arg_topology_weights.py` | Triplet topology weights in 5-kb windows |
| Supplementary Fig. 20A,B | `arg_diagnostics.py` | Whole-interval diversity-fit error by draw |
| Fig. 4B,C | `xpnsl_windows.py` | Matched-window means and one-sided empirical $P$ from raw selscan scores |

For example, run the melpomene diagnostic allele analysis from the repository root.

```bash
scripts=DivergentHistoriesUnderlieWingConvergence
python3 "$scripts/locus_alleles.py" --panel melp \
  --vcf Hmel_chr18.vcf.gz --groups melp_diagnostic_groups.tsv --out out/melp_diagnostic.tsv
```

<details>
<summary>Reproduce color-pattern and genealogy analyses</summary>

The `--groups` input is a headered tab-separated file with `group` and
`sample_id` columns. For alleles and NJ, assign each sample to one group.
For ARG timing, a sample may also belong to a pooled group. A VCF region is
1-based and inclusive. ARG summary and topology coordinates are 0-based and
half-open, with genomic coordinate equal to local tree coordinate plus SINGER's
input start. Preserve the ordering from the phased input when preparing a sample
map or merging invariant and phased VCFs.

Exact reconstruction requires the frozen sample lists and exclusions,
reference builds and locus intervals, relevant genotype panels, NJ background
SNP selections and plotted backbone choices, and retained SINGER draws with
their run provenance. For Fig. 4A, retain the interval-wide node ages and
credible bounds. For Fig. 4B,C, retain the raw selscan scores and the
control-window coordinates. The figure notebooks use panel-specific source
tables. The scripts below produce analysis outputs in the documented formats.

**Fine mapping and allele sharing**

Use SAIGE v1.5.0 for the binary dennis/ray versus postman scan. Use the
frozen eastern cohort and first five PCs in the null model. The archived
runner builds the scan panel with PLINK `--maf 0.05 --geno 0.10` and prunes the
null-model input with `--indep-pairwise 50kb 1 0.2`. Fit Step 1 with
`--traitType=binary --useSparseGRMtoFitNULL=FALSE`. Step 2 uses that model and
variance-ratio file with the unpruned scan panel, one contig per task, and
`--minMAC=20 --minMAF=0 --LOCO=TRUE
--is_Firth_beta=TRUE --pCutoffforFirth=0.05 --is_output_moreDetails=TRUE`.
The study threshold is `0.01 / number of tested SNPs`.

For index LD, use PLINK 1.9 `--r2 gz --ld-snp INDEX_ID --ld-window 999999
--ld-window-kb 1000 --ld-window-r2 0` on the designated SNP panel and use the
retained index IDs. In Supplementary Fig. 9C, the retained Hmel207001o
index at 1,489,083 bp replaces the GWAS index at 1,489,086 bp, which was
absent from the filtered LD panel. For local PCA, query the SNP panel in VCF
order and sum the two allele codes per complete diploid call, leaving incomplete calls as
`NA`. Write one row per SNP with no header and retain a companion contig and
position column file. To compute genotype FST on the matching windows, form
one BED row per complete block of 1,000 SNPs with the first POS minus 1 as
the start and the last POS as the end. Run pixy on the combined SNP and
invariant panel with `--stats fst --fst_type wc --bed_file windows.bed` and
the frozen radiate and Amazon postman sample assignments.

```bash
Rscript "$scripts/local_pca.R" interval.geno.matrix out/pca

python3 "$scripts/locus_alleles.py" --panel erato \
  --vcf Herato_chr18.vcf.gz --groups erato_diagnostic_groups.tsv --out out/erato_diagnostic.tsv
```

For melpomene, the diagnostic anchors are `melp_postman`,
`cydno_pachinus`, and `pardalinus`, serving as A, B, and C respectively.
An allele is diagnostic when its frequency in one anchor exceeds its
frequency in each other anchor by more than 0.9. For erato, contrast two
explicit states in `erato_dennis_ray` and `erato_postman`, with dosage oriented to the
DR-enriched state at sites with a frequency difference above 0.9. Both panels
require at least `max(10, ceiling(n/2))` complete diploid calls per anchor.
Display-only groups do not contribute to ascertainment. Unresolved dosages are `NA`.

**Locus phylogenies**

The study phased and imputed filtered biallelic SNPs with Beagle v5.5 using
default settings and without an external reference panel or genetic map.
Subset phased biallelic and invariant VCFs to the same frozen sample order and
region, using POS-based inclusion. Combine them with `bcftools concat -a`
and sort by coordinate. Retain multi-base invariant REF records in the FASTA.
Use the complete phased SNP panel for NJ. Supply the exact SNP panel used in
each plotted background tree. If the input combines disjoint intervals,
supply the presubset VCF and a region spanning the selected records.

```bash
python3 "$scripts/haplotype_fasta.py" --vcf interval_invbi.vcf.gz \
  --samples locus_samples.txt --fasta out/locus.fasta \
  --site-map out/locus.sites.tsv.gz --report out/locus.conversion.json
iqtree2 -s out/locus.fasta -m MFP -bb 1000 -bnni -alrt 1000 -abayes -nt 16 -safe

python3 "$scripts/prepare_population_nj.py" --vcf phased_snps.vcf.gz \
  --groups melp_nj_groups.tsv --region Hmel218003o:768876-820397 \
  --prefix melp_optix2 --out-dir out/nj_input
Rscript "$scripts/population_nj.R" out/nj_input/melp_optix2.nj_tasks.tsv out/nj
```

The NJ default is the full-SNP backbone. A third R-script argument can supply
the frozen backbone choice as a TSV with `prefix` and `omitted_block`
(`0` for the full panel or `1`–`100` for a particular delete-block tree).
Blocks are consecutive in SNP order and differ in size by at most one SNP.
Support is the percentage of the 100 replicate trees that retain a split.

**SINGER and tree-sequence summaries**

Run SINGER v0.1.8-beta on the complete phased biallelic SNP panel. The study
settings are mutation rate $2.9\times10^{-9}$, recombination-to-mutation
ratio **10**, and sampling every 20 iterations. For a fresh 200-draw run,
`INPUT_PREFIX` is the path to the original uncompressed VCF without the
`.vcf` extension.

```bash
python3 "$SINGER_MASTER" -m 2.9e-9 -ratio 10 -vcf "$INPUT_PREFIX" \
  -output "$SINGER_OUTPUT" -start "$START" -end "$END" -n 200 -thin 20
```

For replication from archived draws, use the draw manifest
mapping collection indices to source run, checkpoints, and original draws.
The locus timing and topology summaries use collection indices 100–199.
Collection indices identify archived draws and need not be sequential
iterations of one independent MCMC chain.
Conversion records node-time adjustments and reconstructs mutation parents.
The optional `--input-vcf` check compares site diversity and phased genotype
vectors against the SINGER input.

```bash
python3 "$scripts/arg_to_tskit.py" --label Hmel_chr18 --draw 100 \
  --nodes Hmel_chr18_singer_nodes_100.txt --branches Hmel_chr18_singer_branches_100.txt \
  --muts Hmel_chr18_singer_muts_100.txt --samples samples.txt \
  --contig Hmel218003o --start 271980 --end 1271980 --input-vcf Hmel_chr18.input.vcf \
  --sample-map out/sample_nodes.tsv --out out/Hmel_chr18_singer_100.trees
```

Convert the remaining draws with the same sample list and sample map, changing
the input filenames, `--draw`, and `--out` for each draw. Use all available
draws for diagnostic traces and the retained draws for locus summaries.

```bash
python3 "$scripts/arg_diagnostics.py" --trees out/Hmel_chr18_singer_*.trees \
  --vcf Hmel_chr18.input.vcf --samples samples.txt --chromosome 18 --out out/melp_arg_diagnostics.tsv
python3 "$scripts/arg_timing.py" --trees out/Hmel_chr18_singer_{100..199}.trees \
  --sample-map out/sample_nodes.tsv --groups melp_timing_groups.tsv \
  --start 768875 --end 820397 --window 200 --out-prefix out/melp_optix2_timing
python3 "$scripts/arg_topology_weights.py" --trees out/Hmel_chr18_singer_{100..199}.trees \
  --sample-map out/sample_nodes.tsv --groups melp_topology_groups.tsv \
  --triplet melp_dennis_ray melp_postman pardalinus \
  --comparison-id dr_melp_postman_melp_pardalinus --start 768875 --end 820397 \
  --pair-labels 'DR melp + postman melp' 'DR melp + pardalinus' 'Postman melp + pardalinus' \
  --window 5000 --out out/melp_optix2_triplets.tsv
```

Timing averages weight each tree by its overlap with the window before
summarizing across draws. Within-group pairwise time is branch diversity
divided by two, including pairs of haplotypes from the same individual.
Compute 95% credible bounds from per-draw interval estimates. Timing tables
report generations. Divide by four to obtain years as in the study. These
are ages of genealogical nodes or pairs of haplotypes.
Triplet weights count each original local tree once per overlapping window
and enumerate all one-haplotype-per-group combinations before normalizing per
draw. For Supplementary Fig. 19B, use triplet `tim_postman cydno_pachinus
melp_postman`, comparison ID `postman_tim_cydpach_postman_melp`, and labels
`Postman timareta + Cydno/pachinus`, `Postman timareta + Postman melpomene`,
and `Cydno/pachinus + Postman melpomene` in AB, AC, BC order.

**XP-nSL matched controls**

Run selscan v3.0.0 with `--xpnsl --vcf TEST --vcf-ref REF --max-extend-nsl 200
--threads 4 --out PREFIX` on paired phased VCFs with identical sites. The DR
cohort is the test and postman is the reference. The helper replays the
empirical test from the archived 10,000 random windows per species (seed
`20261016`). It recalculates their means from raw scores, uses inclusive
coordinates, and reports $(b+1)/(N+1)$. Supply the archived
`xp_nsl_plotting.tsv` or its random-window rows with the same column names.
The Fig. 4 density panels use the per-SNP rows, and the empirical test uses
the matched-window means.

```bash
python3 "$scripts/xpnsl_windows.py" --score-dir xpnsl_scores --controls xp_nsl_plotting.tsv \
  --species melp --focal-file Hmel_chr18_Amazon_dennis_ray_over_postman_m200.xpnsl.out \
  --contig Hmel218003o --start 768876 --end 820397 --out out/melp_xpnsl_controls.tsv
```

</details>

## Speciation and introgression

Scripts are in [`SpeciationIntrogression/`](SpeciationIntrogression/).

| Script | Purpose | Invocation arguments |
| --- | --- | --- |
| `population_statistics.sh` | Windowed pixy statistics and Tajima's D | `pixy`, `tajimas_d`, or `all` |
| `smcpp.sh` | SMC++ conversion and parameter evaluation | `convert`, `estimate`, or `all` |
| `treemix.sh` | Population frequencies, allele-count conversion, and TreeMix | `frequencies`, `counts`, `fit`, or `all` |
| `introgressed_haplotypes.sh` | Beagle imputation and SPrime inference | `impute`, `sprime`, or `all` |
| `ustats.py` | U-statistic candidate-allele identification | None |
| `bpp_quartet.sh` | Quartet BPP locus blocks and A01 control files | `erato` or `melpomene` |
| `bpp_final_model.sh` | Final MSC-I model inputs and optional inference | `erato` or `melpomene` |
| `summarize_topologies.py` | Quartet topology frequencies | None |
| `summarize_parameters.py` | Final MSC-I chain estimates and across-chain summaries | None |
| `savage_dickey_testing.py` | Savage–Dickey testing of MSC-I traces | None |

<details>
<summary>Reproduce speciation and introgression analyses</summary>

`bpp_final_model.sh` prepares inputs by default; set `RUN_BPP=true` to launch
inference. Model inputs are written under `raw_data/`. Final parameter summaries
contain separate numeric `median`, `hpd_low`, and `hpd_high` columns for each
parameter and dataset; HPD endpoints retain the original chain-wise aggregation.
Manuscript-table formatting is separate. U-statistic and Savage–Dickey analyses
remain independent because they estimate distinct quantities.

</details>

## Scope

These scripts preserve the existing analytical commands and settings. They do
not yet implement all procedures described in the evolving manuscripts:

- Genetic-sex inference, explicit BioSample-level run merging, and sex-aware
  haploid Z-chromosome calling are not implemented by `genotyping.sh`.
- `f_statistics.R` performs f2 precomputation, not downstream f-statistic tests.
- BPP summary scripts do not perform ESS/HPD convergence filtering or twin-tower
  relabelling. Locus selection and sample-selection defaults remain explicit in
  the model scripts.

## Software

The workflows use Bash 4 or later, Python, and R. Software requirements depend
on the analysis.

<details>
<summary>Software and packages</summary>

Tools used across the workflows include
fastp, BWA-MEM2, samtools, GATK, GetOrganelle, BLAST+, KING, bedtools, mosdepth,
RepeatModeler, RepeatMasker, bcftools, bgzip/tabix, PLINK, EIGENSOFT, ADMIXTURE,
MAFFT, trimAl, IQ-TREE2, BPP, pixy, SMC++/Singularity, TreeMix, Beagle, SPrime,
SAIGE, SINGER, selscan, and Java. Some AWK expressions require GNU awk.

Python dependencies include cyvcf2, numpy, pandas, scikit-allel, tskit, and
numba. R dependencies include readr, dplyr, tibble, rangeExpansion, admixtools,
lostruct, adegenet, and ape. The study used adegenet v2.1.11 and ape v5.8.1
for population NJ. See the [lostruct installation instructions](https://github.com/petrelharp/local_pca).

</details>

## License

MIT; see `LICENSE`.
