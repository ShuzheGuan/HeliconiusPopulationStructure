# Heliconius population-genomic analyses

This repository contains shared genomic-data processing and analyses of
Heliconius population history, wing-pattern convergence, speciation, and
introgression. The focal datasets comprise _H. melpomene_, _H. erato_, and their
related species.

Scripts are organized by analytical step, without numbered subdirectories or
separate species-launcher files. Edit the settings at the top of each script,
including placeholder paths, reference genomes, sample lists, and population
labels. Check that identifiers match the metadata and input files.

Raw sequencing data and large derived genomic files are not stored here.
Data accessions and archived inputs will be listed at
`<data_repository_or_accessions>`.

## Shared processing: GenotypingAndFileProcessing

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

Each staged shell script accepts a stage name or `all` (the default). For example:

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

## DivergentHistoriesUnderlieWingConvergence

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
bpp --no-pin --cfile <control_file.ctl>
```

The pairwise summary script writes `<model>_estimates.tsv` and
`<model>_summary.tsv`. It retains chain-mean averaging within replicates and
median/minimum/maximum aggregation across replicates. Set the species label and,
for MSC-I, the pair-metadata input before running it.

## SpeciationIntrogression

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
| `summarize_parameters.py` | Final-model chain estimates and numeric summaries | None |
| `savage_dickey_testing.py` | Savage–Dickey testing of MSC-I traces | None |

`bpp_final_model.sh` prepares inputs by default; set `RUN_BPP=true` to launch
inference. Model inputs are written under `raw_data/`. Final parameter summaries
contain separate numeric `median`, `hpd_low`, and `hpd_high` columns for each
parameter and dataset; HPD endpoints retain the original chain-wise aggregation.
Manuscript-table formatting is separate. U-statistic and Savage–Dickey analyses
remain independent because they estimate distinct quantities.

## Scope

These scripts preserve the existing analytical commands and settings. They do
not yet implement all procedures described in the evolving manuscripts:

- Genetic-sex inference, explicit BioSample-level run merging, and sex-aware
  haploid Z-chromosome calling are not implemented by `genotyping.sh`.
- Population NJ inference, SAIGE/fine mapping, diagnostic-allele extraction,
  SINGER, and XP-nSL are not included.
- `f_statistics.R` performs f2 precomputation, not downstream f-statistic tests.
- BPP summary scripts do not perform ESS/HPD convergence filtering or twin-tower
  relabelling. Locus selection and sample-selection defaults remain explicit in
  the model scripts.

## Software

The scripts use Bash 4 or later, Python, R, and the tools required by the selected stage:
fastp, BWA-MEM2, samtools, GATK, GetOrganelle, BLAST+, KING, bedtools, mosdepth,
RepeatModeler, RepeatMasker, bcftools, bgzip/tabix, PLINK, EIGENSOFT, ADMIXTURE,
MAFFT, trimAl, IQ-TREE2, BPP, pixy, SMC++/Singularity, TreeMix, Beagle, SPrime,
and Java. Some AWK expressions require GNU awk.

Python dependencies include cyvcf2, numpy, pandas, and scikit-allel. R dependencies
include readr, dplyr, tibble, rangeExpansion, and admixtools. Record exact software
versions with the archived release.

## License

MIT; see `LICENSE`.
