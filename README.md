# Habib PCR primer designer tool

A browser tool for designing and checking PCR primers, for laboratory science students and researchers.

**Open the tool:** https://mdp11mmh-hue.github.io/Habib-primer-designer/

## What it does

- **Inputs:** pasted DNA, FASTA or GenBank text; an NCBI accession; a mutation (c. or position notation, or brackets such as `[C/G]`); an rsID, loaded automatically from the UCSC Genome Browser (dbSNP 155, hg38 or hg19), with NCBI as a backup.
- **PCR types:** conventional PCR, SYBR Green qPCR, TaqMan qPCR (with probe), RT-PCR across exon junctions, and tetra-primer ARMS-PCR (T-ARMS) for SNP genotyping.
- **Checks:** length, Tm, GC content, GC clamp, hairpins, self- and cross-dimers, base runs, 3′ end stability, each explained in plain words.
- **In silico PCR:** a virtual PCR on the loaded sequence (both strands; for T-ARMS, on each allele), plus one-click checks against the whole genome in UCSC In-Silico PCR and Primer-BLAST.
- **Export:** copy primers as text or CSV.

## How to cite

Habibullah MM. Habib PCR primer designer tool [software]. Jazan University; 2026. doi:10.5281/zenodo.25659131. Available from: https://mdp11mmh-hue.github.io/Habib-primer-designer/

GitHub's **Cite this repository** button (from `CITATION.cff`) gives the same citation in APA and BibTeX.

## Author

Mahmoud M. Habibullah, Department of Medical Laboratory Technology, College of Nursing and Health Sciences, Jazan University, Jazan, Saudi Arabia. mhabibullah@jazanu.edu.sa · ORCID [0000-0002-4155-3379](https://orcid.org/0000-0002-4155-3379)

## Disclaimer

For research and teaching only. This tool is not a medical device and is not for clinical diagnosis. Primer designs and in silico results are predictions: confirm every assay in the laboratory. Provided as is, without warranty of any kind.

## Methods

- Tm: nearest-neighbour, SantaLucia (1998) unified parameters with SantaLucia salt correction and Mg²⁺/dNTP converted to a Na⁺ equivalent, as in Primer3 (matches Primer3 values).
- Hairpins and dimers: nearest-neighbour search over all folds and pairings (mismatches, bulges, loops), following the model in SantaLucia & Hicks (2004); each structure gets a Tm, and above 47 °C (Primer3's default limit) it fails. Against Primer3 on 750 test oligos: hairpins sensitivity 94%, specificity 99%, kappa 0.93; self-dimers 98%, 98%, kappa 0.85.
- Structure parameters: converted from the thermodynamic parameter files distributed with Primer3 (primer3-py 2.4.0, from Primer3 2.6.1), which are released under the GNU GPL v2. Most values match published tables: Watson–Crick stacks (SantaLucia 1998), internal mismatches (Allawi & SantaLucia 1997, 1998; Peyret et al. 1999), dangling ends (Bommarito et al. 2000) and terminal mismatches (SantaLucia & Peyret 2001, patent application WO 01/94611). The loop initiation values and 16 hairpin-loop terminal values are taken from Primer3's files and were not matched to a publication. Details in `PARAMETERS.md`.
- T-ARMS-PCR: Ye S. et al. (2001) Nucleic Acids Research 29(17):e88, with the extra mismatch at −2 by default.
- Data: UCSC Genome Browser (dbSNP 155 track) and NCBI dbSNP / E-utilities. Genome checks link to UCSC In-Silico PCR and Primer-BLAST (Ye J. et al. 2012, BMC Bioinformatics 13:134). No third-party code is included.

## Files

`index.html` (the page), `engine.js` (calculations and design), `app.js` (the interface). No build step.

## Licence

MIT Licence, © 2026 Mahmoud M. Habibullah, for the tool's own code. See `LICENSE`. You may use and adapt the tool if you keep the copyright notice; please cite it as above.

The structure parameter table in `engine.js` was converted from Primer3's parameter files, which are distributed under the GNU General Public License v2. No Primer3 source code is included. See `PARAMETERS.md`.
