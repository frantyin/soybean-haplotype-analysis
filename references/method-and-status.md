# Method and status contract

## Fixed batch method

- Retain biallelic SNPs only.
- Calculate `AN`, `AC`, `AF`, `MAF`, and `F_MISSING` from the current sample set.
- Default to MAF ≥0.01 and site missingness ≤0.10.
- Keep the same samples across all genes; filter sites, not samples.
- Never auto-relax MAF when a locus contains few SNPs.
- Skip BEAGLE only when every retained diploid `GT` is phased with `|`.

## Two analysis scales

Use the manifest flanking region for pairwise local LD. Emit all pairwise values by setting the PLINK report threshold to zero; otherwise missing low-LD pairs would be indistinguishable from absent data.

Use gene body ±2 kb, or an explicit custom interval, to define chromosome haplotypes. If fewer than two variants remain, keep QC/LD outputs but mark the haplotype matrix and network `unavailable`.

## Haplotype semantics

Decode both phased chromosomes independently. Exclude only the chromosome carrying a missing allele and record it in `haplotype_audit.json`. Name complete sequences by descending count, breaking ties lexicographically. Construct a canonical `HapN/HapM` diplotype for samples with two complete chromosomes.

Full frequency tables retain every sequence. Display tables keep frequency ≥1% and at most 12 haplotypes; the remainder becomes `Other`. Network FASTA contains real displayed sequences only.

## Network algorithms

Use `pegas::mjn()` first. Median vectors are inferred nodes and must be visually distinct from observed haplotypes. If MJN fails, try `pegas::haploNet()` and record `warning`. If neither is available, draw a labelled fallback network and record `warning`; never label it MJN.

## Status meanings

- `verified`: required inputs and the stated method completed successfully.
- `warning`: core results exist, but an optional component is unavailable or an explicit fallback was used.
- `blocked`: required identity, assembly, phasing, dependency, or safe-output condition failed.
- `unavailable`: the data do not support that component; this is not evidence of absence.

Resume only when input/parameter fingerprints match and core QC/haplotype components are verified. Optional population unavailability may leave the overall status at `warning` without invalidating the core result.

For `--resume`, the fingerprint covers the VCF, gene manifest, adjacent existing CSI/TBI files, supplied GFF3 and population map, and the recorded run parameters. Changing any of these inputs invalidates reuse, even if the filename stays the same. Older results may not match the updated fingerprint. If reuse is refused, choose a new output directory to preserve the old results; use `--force` only when you intend to replace them.
