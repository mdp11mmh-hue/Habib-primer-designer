# Habib PCR primer designer tool

A browser tool for designing and checking PCR primers, for laboratory science students and researchers.

**Open the tool:** https://mdp11mmh-hue.github.io/habib-primer-designer/

## What it does

- **Inputs:** pasted DNA, FASTA or GenBank text; an NCBI accession; a mutation (c. or position notation, or brackets such as `[C/G]`); an rsID, loaded automatically from the UCSC Genome Browser (dbSNP 155, hg38 or hg19), with NCBI as a backup.
- **PCR types:** conventional PCR, SYBR Green qPCR, TaqMan qPCR (with probe), RT-PCR across exon junctions, and tetra-primer ARMS-PCR (T-ARMS) for SNP genotyping.
- **Checks:** length, Tm, GC content, GC clamp, hairpins, self- and cross-dimers, base runs, 3′ end stability, each explained in plain words.
- **In silico PCR:** a virtual PCR on the loaded sequence (both strands; for T-ARMS, on each allele), plus one-click checks against the whole genome in UCSC In-Silico PCR and Primer-BLAST.
- **Export:** copy primers as text or CSV.

## Methods

- Tm: nearest-neighbour, SantaLucia (1998) unified parameters with SantaLucia salt correction and Mg²⁺/dNTP converted to a Na⁺ equivalent, as in Primer3 (matches Primer3 values).
- Hairpins and dimers: simplified ΔG estimate at 37 °C (agrees with Primer3's pass/fail call for 92–99% of tested oligos).
- T-ARMS-PCR: Ye S. et al. (2001) Nucleic Acids Research 29(17):e88, with the extra mismatch at −2 by default.

## Files

`index.html` (the page), `engine.js` (calculations and design), `app.js` (the interface). No build step.
