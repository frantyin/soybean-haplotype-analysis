# Input contract

## Environment

Run inside WSL2 with `bcftools`, PLINK 1.9, Java, R, `python3`, and `flock`. Supply a BEAGLE 5.4 jar when the input contains unphased `GT` values. The VCF must be bgzip-compressed and indexed with `.csi` or `.tbi`.

The pipeline accepts chromosome aliases `13`, `Chr13`, `Gm13`, and `glyma.Wm82.gnm2.Gm13`, then maps them to the actual VCF contig. Chromosomes must resolve to soybean chromosomes 1–20.

## Gene manifest

Use UTF-8 CSV with this exact header:

```csv
gene_id,annotation_id,assembly,chromosome,start,end,strand,upstream_bp,downstream_bp,hap_start,hap_end
```

- `gene_id`: safe output name containing only letters, digits, `.`, `_`, or `-`.
- `annotation_id`: stable annotation identifier used to match optional GFF3 records.
- `assembly`: explicit coordinate assembly, for example `Wm82.a2.v1`.
- `start,end`: 1-based inclusive gene coordinates.
- `strand`: `+` or `-`.
- `upstream_bp,downstream_bp`: nonnegative local-LD flanks.
- `hap_start,hap_end`: optional custom 1-based inclusive haplotype interval; set both or neither.

When the custom interval is absent, use gene body ±`--hap-flank-bp` (default 2 kb). The LD region uses the manifest upstream/downstream flanks.

## Optional GFF3

Pass both `--gff3` and `--gff3-assembly`. The GFF3 assembly must equal `--assembly`. Exon/intron/UTR features are optional; absence must degrade to a gene-body bar rather than invented structures.

## Optional population map

Use a tab-separated file:

```text
sample_id<TAB>population
```

At least 90% VCF-sample coverage is `verified`; partial nonzero overlap is `warning`; zero overlap is `unavailable`. Never transfer population labels between datasets solely because both came from SoyBase or SoyOD.

## CLI

Run `scripts/run_haplotype_batch.sh --help` for all flags. Always run `--dry-run` before the first analysis. `--resume` and `--force` are mutually exclusive.
