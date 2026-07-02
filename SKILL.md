---
name: soybean-haplotype-analysis
description: Use when analyzing soybean gene-centered haplotypes from VCF files, running GmHapMap or Wm82 batch loci, interpreting phased haplotypes versus diplotypes, calculating local LD, or producing publication-quality soybean haplotype figures.
---

# Soybean Haplotype Analysis

## Overview

Run a reproducible, gene-centered soybean haplotype workflow without the legacy `config.sh` framework. Keep assembly identity, phased chromosome haplotypes, individual diplotypes, local LD, optional population metadata, and plot provenance explicit.

## Required workflow

1. Read `references/input-contract.md` before preparing inputs or running commands.
2. Copy `assets/gene-list-template.csv` and enter verified Wm82 coordinates. Never infer or convert coordinates silently.
3. Run `scripts/run_haplotype_batch.sh --dry-run` first. Resolve every blocked validation before analysis.
4. Run the batch pipeline in WSL2 with the configured `soy-hap` environment.
5. Inspect `batch_summary.tsv`, each `status.json`, `run_manifest.json`, and `commands.log` before interpreting figures.
6. Read `references/method-and-status.md` before changing QC, haplotype intervals, phasing, LD, network, or resume behavior.
7. Read `references/figure-spec.md` when reviewing or adapting publication figures.

## Quick start

```bash
conda activate soy-hap
bash scripts/run_haplotype_batch.sh \
  --gene-list genes.csv \
  --vcf input.vcf.gz \
  --assembly Wm82.a2.v1 \
  --output results \
  --beagle scripts/beagle.28Jun21.220.jar \
  --jobs 4 --threads 4 --dry-run
```

Remove `--dry-run` only after validation succeeds. Add `--gff3 FILE --gff3-assembly Wm82.a2.v1` for verified exon/intron models. Add `--population-map FILE` only when its sample IDs correspond to the VCF.

## Scientific guardrails

- Treat the flanking window as local LD context; call its distance plot `ld_vs_distance`, not genome-wide LD decay.
- Define `Hap1...HapN` from phased chromosomes. Report individual two-haplotype combinations separately as diplotypes.
- Keep MAF and missingness fixed across a batch; never relax thresholds silently.
- Display frequency ≥1% and at most 12 haplotypes; retain all classes in full tables. Never create an `Other` network sequence.
- Use `pegas::mjn()` for median-joining networks. If it fails, label `haploNet` or fallback output explicitly.
- Draw exon/intron/UTR only from assembly-matched GFF3. Otherwise draw a strand-aware gene-body bar.
- Generate population panels only after sample overlap validation. `unavailable` is not negative evidence.

## Data safety

Treat every `raw/` directory and source VCF as read-only. Write only to a new output directory. Use `--resume` for matching fingerprints or `--force` for an intentional replacement; do not manually delete source data.
