# Publication figure specification

## Deliverables

Generate the following in PDF, SVG, 600-dpi PNG, and LZW-compressed TIFF:

- `figure_main`: journal-style composite.
- `panel_a_locus_haplotypes`: gene model, variants, nucleotide haplotype matrix.
- `panel_b_ld_heatmap`: complete triangular pairwise `r²` heatmap.
- `panel_c_haplotype_network`: algorithm-labelled network.
- `panel_d_haplotype_frequency`: overall frequency bars.
- `panel_e_population_frequency`: optional verified population panel.
- `ld_vs_distance`: descriptive local pairwise LD versus physical distance.

Store all plotted tables under `04_plot_data/`.

## Visual system

Use a 180-mm double-column composite, Helvetica-compatible sans-serif text, restrained line weights, white background, and color-blind-safe colors. Keep panel letters consistent across individual and composite output. Prefer frequency bars over decorative pies; use pie sectors only when verified population composition is encoded within network nodes.

Allele colors are stable: A green, C blue, G orange, T vermilion. Median vectors use white fill with a dark border. Do not encode `Other` as a network node.

## Adaptive behavior

- Without GFF3, show only the strand-aware gene body.
- With assembly-matched GFF3, show documented exon/CDS/UTR features.
- Without matching population metadata, omit panel E and reflow the composite.
- With fewer than two haplotype variants, do not fabricate an allele matrix or network.
- For dense loci, keep the top display classes and leave full detail in TSV outputs.

## Review checklist

Confirm physical coordinates, strand, labels, frequencies, algorithm name, font embedding, dimensions, clipping, raster DPI, and consistency between plot data and visible marks. Do not interpret a visually attractive fallback as stronger evidence than its status permits.
