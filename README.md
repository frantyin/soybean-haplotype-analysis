# Soybean Haplotype Analysis

A gene-centered batch workflow for soybean population genomics. Starting from an indexed VCF and verified gene coordinates, it produces phased chromosome haplotypes, individual diplotypes, and local linkage disequilibrium (LD) summaries. Each locus records the inputs, commands, software versions, and status behind its results.

## Try the workflow without a research dataset

Use the [synthetic one-gene example](examples/synthetic/README.md) to check the difference between chromosome-level haplotype counts and sample-level diplotypes. The quick check uses the real extractor with invented inputs and requires only Bash, Python 3, and standard shell utilities:

```bash
bash examples/synthetic/quick_check.sh
```

To run the test suite from Linux or WSL:

```bash
python3 -m unittest discover -s tests -v
```

Core tests use small fixtures. Integration tests build an indexed synthetic VCF and exercise the real pipeline and plotting tools when the required commands are installed. Tests report a skip when a required command is missing.

## Analyze your own VCF

Run from the repository root in Bash (the full workflow targets WSL2). Install Python 3, bcftools with the `+fill-tags` plugin, PLINK 1.9, Java, R/Rscript, and flock. For network figures, install the R packages ape and pegas. Supply your own BEAGLE 5.4 JAR for unphased data; the JAR is not bundled. The VCF must be bgzip-compressed with a `.csi` or `.tbi` index.

Copy the CSV template, then replace the sample row with your own 1-based inclusive, assembly-matched coordinates.

```bash
cp assets/gene-list-template.csv genes.csv
# Edit genes.csv and set the path and assembly below before running.
vcf=/path/to/soybean.vcf.gz
args=(--gene-list genes.csv --vcf "$vcf" --assembly Wm82.a2.v1 \
      --output results --jobs 1 --threads 4)
# For unphased GT, also set: args+=(--beagle /path/to/beagle-5.4.jar)

bash scripts/run_haplotype_batch.sh "${args[@]}" --dry-run
# Review the planned intervals before running the analysis.
bash scripts/run_haplotype_batch.sh "${args[@]}"
```

The dry run validates inputs and reports the planned intervals; it does not test phasing or all runtime dependencies. Add `--gff3 FILE --gff3-assembly NAME` for matching annotations; add `--population-map FILE` only when the labels correspond to sample IDs in your VCF.

## Interpret the outputs

- **Two intervals:** Manifest flanks define the local LD window. The default haplotype interval is the gene body plus 2 kb on either side, unless explicitly overridden. A local LD-versus-distance figure is not a genome-wide LD decay estimate.
- **Fixed QC:** Retains biallelic SNPs; defaults to MAF ≥1% and site missingness ≤10%, calculated from the current samples. Sparse loci do not trigger automatic threshold relaxation.
- **Separate units:** Haplotypes describe phased chromosomes; diplotypes describe two haplotypes in an individual. Full tables retain all sequence classes, while a displayed `Other` category does not become a network sequence.
- **Audit trail:** Start with `batch_summary.tsv` and the locus-level `status.json`, `run_manifest.json`, `commands.log`, and `software_versions.tsv`. Network fallbacks are labeled. An unavailable component does not establish biological absence.

See the [input contract](references/input-contract.md), [method and status notes](references/method-and-status.md), and [figure specifications](references/figure-spec.md). For agent workflows, see [SKILL.md](SKILL.md).
