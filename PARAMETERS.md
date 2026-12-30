# Structure parameters: sources and licence

The hairpin and dimer calculator in `engine.js` uses the nearest-neighbour model described by SantaLucia & Hicks (2004). Its code is written independently. Its parameter values (table `P` in `engine.js`) were converted from the thermodynamic parameter files distributed with Primer3 (`primer3_config`, primer3-py 2.4.0, from Primer3 2.6.1).

## Licence

Primer3 and its parameter files are released under the GNU General Public License v2. No Primer3 source code is included in this tool. The tool's own code is under the MIT licence (`LICENSE`). Numbers taken from published papers are cited to those papers below.

## How the values were checked (30 Dec 2026)

Each value in `P` was compared with Biopython's transcriptions of the published tables (`Bio.SeqUtils.MeltingTemp`, Biopython 1.89), which name the paper behind each table. A motif read from either strand counts as the same motif. The original papers' tables were not opened: SantaLucia & Hicks (2004) and the Biochemistry papers are behind paywalls, and the PubMed Central copies of SantaLucia (1998) and Bommarito et al. (2000) were not readable from the checking environment. The comparison script and its output are in the validation package (`param-audit/audit.py`, `param-audit/audit_output.txt`).

| Parameter group | Primer3 file | Published source (as named by Biopython) | Result |
| --- | --- | --- | --- |
| Watson–Crick stacks | `stack.dh`, `stack.ds` | SantaLucia (1998) PNAS 95:1460 | All 16 table entries match (10 motifs) |
| Watson–Crick stacks | same | SantaLucia & Hicks (2004) Table 1 | 9 of 10 motifs match; AA/TT is −7.9 / −22.2 here, −7.6 / −21.3 in 2004 |
| Internal single mismatches | `stackmm.dh`, `stackmm.ds` | Allawi & SantaLucia (1997) Biochemistry 36:10581; (1998) Biochemistry 37:2170 and 37:9435; (1998) Nucleic Acids Res 26:2694; Peyret et al. (1999) Biochemistry 38:3468 | All 100 table entries match |
| Dangling ends | `dangle.dh`, `dangle.ds` | Bommarito et al. (2000) Nucleic Acids Res 28:1929 | All 32 values match |
| Terminal mismatches, duplex ends | `tstack.dh`, `tstack_tm_inf.ds` | SantaLucia & Peyret (2001) patent application WO 01/94611 | 94 of 96 table entries match; AC/TC (and its reverse, CT/CA) has ΔS −0.5 here, +0.5 in the transcription |
| Terminal mismatches, hairpin loops | `tstack2.dh`, `tstack2.ds` | same | Same 94 match and same AC/TC difference; 16 more entries (Watson–Crick pairs) have no published counterpart |
| Loop initiation (hairpin, bulge, internal; 1–30 nt) | `loops.dh`, `loops.ds` | none found | Not matched to a publication |
| Terminal A·T penalty (2.2 kcal/mol, 6.9 cal/K/mol) | in `engine.js` | SantaLucia & Hicks (2004) Table 1 | Matches |
| Tri- and tetraloop bonuses | `triloop.*`, `tetraloop.*` | — | Not used |

Units: ΔH in kcal/mol, ΔS in cal/(K·mol).

## Values found only in Primer3's files

**Hairpin-loop terminal values where both pairs are Watson–Crick** (`tstack2`, used for the first pair inside a hairpin loop when the two loop bases could pair):

| Motif (5′→3′ / 3′→5′) | ΔH | ΔS |
| --- | --- | --- |
| AA/TT, TT/AA | −5.0 | −13.5 |
| AT/TA | −5.0 | −13.6 |
| TA/AT | −5.0 | −14.2 |
| AC/TG, AG/TC, CA/GT, CT/GA, GA/CT, GT/CA, TC/AG, TG/AC | −6.0 | −16.1 |
| CC/GG, CG/GC, GC/CG, GG/CC | −7.0 | −19.3 |

**Loop initiation.** Primer3 stores these as entropies with ΔH = 0. The table gives the equivalent ΔG°37 in kcal/mol (ΔG = −310.15 × ΔS / 1000). A dash means not allowed. Loops longer than 30 nt are extrapolated with 2.44·RT·ln(n/30).

| Loop length (nt) | Hairpin | Bulge | Internal |
| --- | --- | --- | --- |
| 1 | — | 4.00 | — |
| 2 | — | 2.90 | — |
| 3 | 3.50 | 3.10 | 3.20 |
| 4 | 3.50 | 3.20 | 3.60 |
| 5 | 3.30 | 3.30 | 4.00 |
| 6 | 4.00 | 3.50 | 4.40 |
| 7 | 4.20 | 3.70 | 4.60 |
| 8 | 4.30 | 3.90 | 4.80 |
| 9 | 4.50 | 4.10 | 4.90 |
| 10 | 4.60 | 4.30 | 4.90 |
| 11 | 4.74 | 4.44 | 5.04 |
| 12 | 5.00 | 4.50 | 5.20 |
| 13 | 5.12 | 4.62 | 5.32 |
| 14 | 5.10 | 4.80 | 5.40 |
| 15 | 5.20 | 4.90 | 5.50 |
| 16 | 5.30 | 5.00 | 5.60 |
| 17 | 5.39 | 5.09 | 5.69 |
| 18 | 5.50 | 5.20 | 5.80 |
| 19 | 5.58 | 5.28 | 5.88 |
| 20 | 5.70 | 5.30 | 5.90 |
| 21 | 5.77 | 5.37 | 5.97 |
| 22 | 5.84 | 5.44 | 6.04 |
| 23 | 5.91 | 5.51 | 6.11 |
| 24 | 5.97 | 5.57 | 6.17 |
| 25 | 6.10 | 5.60 | 6.30 |
| 26 | 6.16 | 5.66 | 6.36 |
| 27 | 6.22 | 5.71 | 6.41 |
| 28 | 6.27 | 5.77 | 6.47 |
| 29 | 6.32 | 5.82 | 6.52 |
| 30 | 6.30 | 5.90 | 6.60 |

## Other constants in `engine.js`

- Internal loop asymmetry: +0.3 kcal/mol per nucleotide of difference.
- Loop extrapolation beyond 30 nt: 2.44·RT·ln(n/30).
- Salt correction: 0.368 · ln[Na⁺ equivalent] per nearest-neighbour step, with Na⁺ equivalent = Na⁺ + 120·√(Mg²⁺ − dNTP) (von Ahsen et al. 2001, Clin Chem 47:1956).

These follow the forms used by SantaLucia & Hicks (2004) and Primer3; the 2004 paper itself was not opened to confirm them.
