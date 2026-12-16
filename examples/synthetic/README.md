# Synthetic one-gene example

These invented genotypes and coordinates do not represent real soybean samples,
variants, or a real assembly. Run all commands from the repository root in Bash.

## Quick extractor check (Python 3, Bash and standard shell utilities)

```bash
bash examples/synthetic/quick_check.sh
```

This selects the two known retained haplotype sites and calls the actual Python
extractor on the same sample/query format the batch runner uses. The check
exercises chromosome and individual counts, not VCF indexing, QC, LD, or plots.

## Full batch (WSL2)

Install Python 3, bcftools including the fill-tags plugin, PLINK 1.9
(`plink` on PATH), Java, R/Rscript and flock. R packages ape/pegas may be needed
for network figures. No BEAGLE JAR is needed for this already phased example.
Use a fresh temporary output location to avoid modifying existing results.

```bash
demo=examples/synthetic
work=$(mktemp -d)
bcftools view -Oz -o "$work/toy.vcf.gz" "$demo/toy.vcf"
bcftools index "$work/toy.vcf.gz"
args=(--gene-list "$demo/genes.csv" --vcf "$work/toy.vcf.gz"
      --assembly ToyAssembly --population-map "$demo/populations.tsv"
      --output "$work/results" --jobs 1 --threads 1)
bash scripts/run_haplotype_batch.sh "${args[@]}" --dry-run
bash scripts/run_haplotype_batch.sh "${args[@]}"
printf 'Results: %s\n' "$work/results"
```

Dry-run intervals are LD `Chr01:90–150` and HAP `Chr01:110–130` on VCF contig
`1` (the exact printed chromosome label can be normalized). Under the default
QC, the summary counts should be **4 input → 3 QC → 2 haplotype variants**.
Site 120 fails the fixed ≤10% site missingness cutoff: one of four samples is
missing (25%). Site 95 passes QC but is outside the HAP interval. Site
missingness is evaluated across the input samples, not separately by group.

Read `batch_summary.tsv`, then `ToyGene/status.json` and
`ToyGene/03_haplotypes/`:

| Haplotype sequence (sites 110, 130) | Chromosome count | Frequency |
|---|---:|---:|
| AC | 3 | 3/8 |
| GT | 3 | 3/8 |
| AT | 2 | 2/8 |

`haplotype_frequency.tsv` summarizes the eight chromosome copies.
`sample_haplotypes.tsv` instead has four individuals: Toy01 AC + AC,
Toy02 AC + GT, Toy03 GT + GT, and Toy04 AT + AT. File labels such as
`Hap1` are assigned by the extractor; compare sequences via the frequency table.
The optional population map covers all four sample IDs and should be
`verified`. Population counts are chromosome counts: GroupA AC=3 and GT=1;
GroupB AT=2 and GT=2. No biological inference is intended from this example.
If a downstream component is unavailable, inspect `ToyGene/commands.log`
before interpreting missing output.
