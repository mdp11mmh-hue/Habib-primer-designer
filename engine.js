/* Primer design engine: thermodynamics, checks, input parsing and design for
   conventional PCR, qPCR (SYBR / TaqMan), RT-PCR exon-junction and T-ARMS-PCR.
   Hairpins and dimers: nearest-neighbour dynamic programming following the model in
   SantaLucia & Hicks (2004), with structure Tm, checked against Primer3's 47 °C default limit.
   Parameter sources and licence: see PARAMETERS.md.
   Tm: nearest-neighbour, SantaLucia 1998 unified parameters, SantaLucia salt
   correction with Mg2+/dNTP converted to Na+ equivalents (as Primer3 does). */
(function (root) {
'use strict';
const COMP = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
const rc = s => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || 'N'; return o; };
const comp = b => COMP[b] || 'N';

// SantaLucia 1998 unified NN: [dH kcal/mol, dS cal/K/mol]
const NN = {
  AA: [-7.9, -22.2], TT: [-7.9, -22.2], AT: [-7.2, -20.4], TA: [-7.2, -21.3],
  CA: [-8.5, -22.7], TG: [-8.5, -22.7], GT: [-8.4, -22.4], AC: [-8.4, -22.4],
  CT: [-7.8, -21.0], AG: [-7.8, -21.0], GA: [-8.2, -22.2], TC: [-8.2, -22.2],
  CG: [-10.6, -27.2], GC: [-9.8, -24.4], GG: [-8.0, -19.9], CC: [-8.0, -19.9]
};
const T37 = 310.15;
const DEF_COND = { na: 50, mg: 1.5, dntp: 0.6, oligo: 50 }; // mM, mM, mM, nM

function naEq(c) {
  let mg = +c.mg || 0, d = +c.dntp || 0;
  if (mg === 0) d = 0;
  if (mg < d) mg = d;
  return (+c.na || 0) + 120 * Math.sqrt(mg - d);
}
function stackDG(x, y, saltTerm) { const p = NN[x + y]; return p ? p[0] - T37 * p[1] / 1000 + saltTerm : 0; }
function saltTermFor(c) { return -T37 * 0.368 * Math.log(naEq(c) / 1000) / 1000; }

function tm(s, c = DEF_COND) {
  s = s.toUpperCase();
  if (s.length < 2 || /[^ACGT]/.test(s)) return NaN;
  let h = 0, S = 0;
  for (let i = 0; i < s.length - 1; i++) { const p = NN[s[i] + s[i + 1]]; h += p[0]; S += p[1]; }
  for (const e of [s[0], s[s.length - 1]]) {
    if (e === 'G' || e === 'C') { h += 0.1; S += -2.8; } else { h += 2.3; S += 4.1; }
  }
  S += 0.368 * (s.length - 1) * Math.log(naEq(c) / 1000);
  const ct = c.oligo * 1e-9;
  let k = ct / 4;
  if (s === rc(s)) { S += -1.4; k = ct; }
  return h * 1000 / (S + 1.987 * Math.log(k)) - 273.15;
}
function gc(s) { let n = 0; for (const b of s) if (b === 'G' || b === 'C') n++; return 100 * n / s.length; }

// ---- secondary structure (hairpins, dimers): nearest-neighbour dynamic programming ----
/* Secondary-structure thermodynamics for primers: hairpins and duplexes (self- and cross-dimers).
   The code is written independently and follows the nearest-neighbour model described by
   SantaLucia & Hicks (2004, Annu Rev Biophys Biomol Struct 33:415): Watson-Crick stacks, single
   internal mismatches, terminal mismatches, dangling ends, bulges, internal and hairpin loops
   (up to 30 nt, extrapolated beyond) and the terminal A·T penalty. Tri- and tetraloop bonuses are
   not used: with them the calculator agreed less well with Primer3 on the calibration set.
   Structure Tm follows the usual two-state formulas. Where several end treatments are possible,
   the most stable is used (chosen by agreement with Primer3 on half the test set).

   Parameter values (table P below) were converted from the thermodynamic parameter files
   distributed with Primer3 (primer3_config, primer3-py 2.4.0, from Primer3 2.6.1). Primer3 and
   those files are released under the GNU General Public License v2. No Primer3 source code is
   included. Checked against published tables (details in PARAMETERS.md):
   - Watson-Crick stacks: SantaLucia (1998) PNAS 95:1460. AA/TT is the 1998 value (-7.9, -22.2);
     the 2004 review gives -7.6, -21.3.
   - Internal single mismatches: Allawi & SantaLucia (1997) Biochemistry 36:10581; (1998)
     Biochemistry 37:2170 and 37:9435; (1998) Nucleic Acids Res 26:2694; Peyret et al. (1999)
     Biochemistry 38:3468.
   - Dangling ends: Bommarito et al. (2000) Nucleic Acids Res 28:1929.
   - Terminal mismatches: SantaLucia & Peyret (2001) patent application WO 01/94611. One entry
     (AC/TC) has dS -0.5 here and +0.5 in the published transcription checked.
   - Terminal A·T penalty (2.2, 6.9): SantaLucia & Hicks (2004).
   Taken from Primer3's files and not matched to a publication: the loop initiation entropies
   (hairpin, bulge, internal; 1-30 nt) and 16 hairpin-loop terminal values for Watson-Crick pairs
   (tstack2). */
const TH = (function () {
const P = {"stackH":[null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7900.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8400.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7800.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7200.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8500.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8000.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-10600.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7800.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8200.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-9800.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8000.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8400.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7200.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8200.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-8500.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7900.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null],"stackS":[null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.2,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.4,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-21.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-20.4,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.7,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-19.9,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-27.2,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-21.0,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.2,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-24.4,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-19.9,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.4,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-21.3,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.2,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.7,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-22.2,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null],"mmH":[null,null,null,4700.0,null,null,null,7600.0,null,null,null,3000.0,1200.0,2300.0,-600.0,null,null,null,-2900.0,null,null,null,-700.0,null,null,null,500.0,null,5300.0,0.0,null,700.0,null,-900.0,null,null,null,600.0,null,null,null,-4000.0,null,null,-700.0,null,-3100.0,1000.0,1200.0,null,null,null,5300.0,null,null,null,-700.0,null,null,null,null,-1200.0,-2500.0,-2700.0,null,null,null,3400.0,null,null,null,6100.0,-900.0,1900.0,-700.0,null,null,null,null,1000.0,null,null,5200.0,null,null,null,3600.0,null,600.0,-1500.0,null,-800.0,null,null,5200.0,null,null,1900.0,null,null,null,-1500.0,null,null,-4000.0,null,-4900.0,-4100.0,null,-1500.0,null,null,2300.0,null,null,null,0.0,null,null,null,null,-1500.0,-2800.0,-5000.0,-1200.0,null,null,null,null,null,null,700.0,-2900.0,5200.0,-600.0,null,null,null,null,1600.0,null,null,null,-1300.0,null,null,-600.0,null,-700.0,3600.0,null,2300.0,null,null,-6000.0,null,null,null,-4400.0,null,null,-700.0,null,null,500.0,null,-6000.0,3300.0,null,-4900.0,null,null,null,-2800.0,null,5800.0,-600.0,null,null,null,null,5200.0,-4400.0,-2200.0,-3100.0,null,null,null,-2500.0,null,4100.0,null,4700.0,3400.0,700.0,null,null,null,null,1200.0,null,null,null,-100.0,null,null,null,200.0,7600.0,6100.0,null,1200.0,null,null,2300.0,null,null,null,3300.0,null,null,null,-2200.0,null,3000.0,null,1600.0,-100.0,null,-800.0,null,null,null,-4100.0,null,-1400.0,null,-5000.0,null,null,null,1000.0,-1300.0,200.0,700.0,null,null,null,1000.0,null,5800.0,null,-2700.0,null,null,null],"mmS":[null,null,null,12.9,null,null,null,20.2,null,null,null,7.4,1.7,4.6,-2.3,null,null,null,-9.8,null,null,null,-3.8,null,null,null,3.2,null,14.6,-4.4,null,0.2,null,-4.2,null,null,null,-0.6,null,null,null,-13.2,null,null,-2.3,null,-9.5,0.9,1.7,null,null,null,14.6,null,null,null,-2.3,null,null,null,null,-6.2,-8.3,-10.8,null,null,null,8.0,null,null,null,16.4,-4.2,3.7,-2.3,null,null,null,null,0.7,null,null,14.2,null,null,null,8.9,null,-0.6,-7.2,null,-4.5,null,null,13.5,null,null,3.7,null,null,null,-7.2,null,null,-13.2,null,-15.3,-11.7,null,-6.1,null,null,4.6,null,null,null,-4.4,null,null,null,null,-6.1,-8.0,-15.8,-6.2,null,null,null,null,null,null,0.7,-9.8,14.2,-1.0,null,null,null,null,3.6,null,null,null,-5.3,null,null,-1.0,null,-3.8,8.9,null,5.4,null,null,-15.8,null,null,null,-12.3,null,null,-2.3,null,null,3.2,null,-15.8,10.4,null,-15.3,null,null,null,-8.0,null,16.3,-2.3,null,null,null,null,13.5,-12.3,-8.4,-9.5,null,null,null,-8.3,null,9.5,null,12.9,8.0,0.7,null,null,null,null,0.7,null,null,null,-1.7,null,null,null,-1.5,20.2,16.4,null,0.7,null,null,5.4,null,null,null,10.4,null,null,null,-8.4,null,7.4,null,3.6,-1.7,null,-4.5,null,null,null,-11.7,null,-6.2,null,-15.8,null,null,null,0.7,-5.3,-1.5,0.2,null,null,null,0.9,null,16.3,null,-10.8,null,null,null],"danH":[0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-500.0,4700.0,-4100.0,-3800.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-5900.0,-2600.0,-3200.0,-5200.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-2100.0,-200.0,-3900.0,-4400.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-700.0,4400.0,-1600.0,2900.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-2900.0,-4100.0,-4200.0,-200.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-3700.0,-4000.0,-3900.0,-4900.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,-6300.0,-4400.0,-5100.0,-4000.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,200.0,600.0,-1100.0,-6900.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0],"danS":[null,null,null,null,null,null,null,null,null,null,null,null,-1.1,14.2,-13.1,-12.6,null,null,null,null,null,null,null,null,-16.5,-7.4,-10.4,-15.0,null,null,null,null,null,null,null,null,-3.9,-0.1,-11.2,-13.1,null,null,null,null,null,null,null,null,-0.8,14.9,-3.6,10.4,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null,-7.6,-13.0,-15.0,-0.5,null,null,null,null,null,null,null,null,-10.0,-11.9,-10.9,-13.8,null,null,null,null,null,null,null,null,-17.1,-12.6,-14.0,-10.9,null,null,null,null,null,null,null,null,2.3,3.3,-1.6,-20.0,null,null,null,null,null,null,null,null,null,null,null,null],"tsH":[0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,-2700.0,0.0,0.0,0.0,-2400.0,-3100.0,-1600.0,-1900.0,0.0,0.0,0.0,-8000.0,0.0,0.0,0.0,-3200.0,0.0,0.0,0.0,-4600.0,0.0,-1800.0,-100.0,0.0,-900.0,0.0,-4300.0,0.0,0.0,0.0,-2700.0,0.0,0.0,0.0,-6000.0,0.0,0.0,-2500.0,0.0,-1100.0,-3200.0,-3100.0,0.0,0.0,0.0,-1800.0,0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,0.0,-2300.0,-3500.0,-2400.0,0.0,0.0,0.0,-2300.0,0.0,0.0,0.0,-700.0,-4300.0,-2600.0,-3900.0,0.0,0.0,0.0,0.0,-700.0,0.0,0.0,-5000.0,0.0,0.0,0.0,-3900.0,0.0,-2700.0,-2100.0,0.0,-3200.0,0.0,0.0,-3000.0,0.0,0.0,-2600.0,0.0,0.0,0.0,-2100.0,0.0,0.0,-6000.0,0.0,-3800.0,-3800.0,0.0,-3900.0,0.0,0.0,-1600.0,0.0,0.0,0.0,-100.0,0.0,0.0,0.0,0.0,-3900.0,-6600.0,-6100.0,-2300.0,0.0,0.0,0.0,0.0,0.0,0.0,-2000.0,-8000.0,-5000.0,-4300.0,0.0,0.0,0.0,0.0,-1100.0,0.0,0.0,0.0,-3600.0,0.0,0.0,-4300.0,0.0,-3200.0,-3900.0,0.0,-4900.0,0.0,0.0,-700.0,0.0,0.0,0.0,-5900.0,0.0,0.0,-3900.0,0.0,0.0,-4600.0,0.0,-700.0,-5700.0,0.0,-3800.0,0.0,0.0,0.0,-6600.0,0.0,0.0,-1900.0,0.0,0.0,0.0,0.0,-3000.0,-5900.0,-7400.0,-1100.0,0.0,0.0,0.0,-3500.0,0.0,0.0,0.0,-2500.0,-2300.0,-2000.0,-7200.0,0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,-3900.0,0.0,0.0,0.0,-3200.0,-2700.0,-700.0,0.0,-2500.0,0.0,0.0,-4900.0,0.0,0.0,0.0,-5700.0,0.0,0.0,0.0,-7400.0,0.0,-2400.0,0.0,-1100.0,-3900.0,0.0,-3200.0,0.0,0.0,0.0,-3800.0,0.0,0.0,0.0,-6100.0,0.0,0.0,0.0,-700.0,-3600.0,-3200.0,-900.0,0.0,0.0,0.0,-3200.0,0.0,0.0,0.0,-2400.0,0.0,0.0,0.0],"tsS":[null,null,null,-6.3,null,null,null,-7.0,null,null,null,-5.8,-7.8,-4.0,-4.4,null,null,null,-22.5,null,null,null,-7.1,null,null,null,-11.4,null,-3.8,-0.5,null,-1.7,null,-10.7,null,null,null,-6.0,null,null,null,-15.5,null,null,-5.9,null,-2.1,-8.7,-7.8,null,null,null,-3.8,null,null,null,-5.9,null,null,null,null,-6.3,-9.4,-6.5,null,null,null,-5.9,null,null,null,-1.3,-10.7,-5.9,-9.6,null,null,null,null,-1.2,null,null,-13.8,null,null,null,-10.6,null,-6.0,-5.1,null,-8.0,null,null,-7.8,null,null,-5.9,null,null,null,-5.1,null,null,-15.5,null,-9.5,-9.0,null,-10.6,null,null,-4.0,null,null,null,-0.5,null,null,null,null,-10.6,-18.7,-16.9,-6.3,null,null,null,null,null,null,-4.7,-22.5,-13.8,-11.1,null,null,null,null,-2.7,null,null,null,-9.8,null,null,-11.1,null,-7.1,-10.6,null,-13.5,null,null,-19.2,null,null,null,-16.1,null,null,-9.6,null,null,-11.4,null,-19.2,-15.9,null,-9.5,null,null,null,-18.7,null,null,-4.4,null,null,null,null,-7.8,-16.1,-21.2,-2.1,null,null,null,-9.4,null,null,null,-6.3,-5.9,-4.7,null,null,null,null,-6.3,null,null,null,-10.5,null,null,null,-8.9,-7.0,-1.3,null,-6.3,null,null,-13.5,null,null,null,-15.9,null,null,null,-21.2,null,-5.8,null,-2.7,-10.5,null,-8.0,null,null,null,-9.0,null,null,null,-16.9,null,null,null,-1.2,-9.8,-8.9,-1.7,null,null,null,-8.7,null,null,null,-6.5,null,null,null],"ts2H":[0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,-2700.0,0.0,0.0,0.0,-2400.0,-3100.0,-1600.0,-1900.0,-5000.0,0.0,0.0,-8000.0,0.0,0.0,0.0,-3200.0,0.0,0.0,0.0,-4600.0,0.0,-1800.0,-100.0,-6000.0,-900.0,0.0,-4300.0,0.0,0.0,0.0,-2700.0,0.0,0.0,0.0,-6000.0,0.0,0.0,-2500.0,-6000.0,-1100.0,-3200.0,-3100.0,0.0,0.0,0.0,-1800.0,0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,-5000.0,-2300.0,-3500.0,-2400.0,0.0,0.0,0.0,-2300.0,0.0,0.0,0.0,-700.0,-4300.0,-2600.0,-3900.0,-6000.0,0.0,0.0,0.0,-700.0,0.0,0.0,-5000.0,0.0,0.0,0.0,-3900.0,0.0,-2700.0,-2100.0,-7000.0,-3200.0,0.0,0.0,-3000.0,0.0,0.0,-2600.0,0.0,0.0,0.0,-2100.0,0.0,0.0,-6000.0,-7000.0,-3800.0,-3800.0,0.0,-3900.0,0.0,0.0,-1600.0,0.0,0.0,0.0,-100.0,0.0,0.0,0.0,-6000.0,-3900.0,-6600.0,-6100.0,-2300.0,0.0,0.0,0.0,0.0,0.0,0.0,-2000.0,-8000.0,-5000.0,-4300.0,-6000.0,0.0,0.0,0.0,-1100.0,0.0,0.0,0.0,-3600.0,0.0,0.0,-4300.0,0.0,-3200.0,-3900.0,-7000.0,-4900.0,0.0,0.0,-700.0,0.0,0.0,0.0,-5900.0,0.0,0.0,-3900.0,0.0,0.0,-4600.0,-7000.0,-700.0,-5700.0,0.0,-3800.0,0.0,0.0,0.0,-6600.0,0.0,0.0,-1900.0,0.0,0.0,0.0,-6000.0,-3000.0,-5900.0,-7400.0,-1100.0,0.0,0.0,0.0,-3500.0,0.0,0.0,0.0,-2500.0,-2300.0,-2000.0,-5000.0,0.0,0.0,0.0,-2500.0,0.0,0.0,0.0,-3900.0,0.0,0.0,0.0,-3200.0,-2700.0,-700.0,-6000.0,-2500.0,0.0,0.0,-4900.0,0.0,0.0,0.0,-5700.0,0.0,0.0,0.0,-7400.0,0.0,-2400.0,-6000.0,-1100.0,-3900.0,0.0,-3200.0,0.0,0.0,0.0,-3800.0,0.0,0.0,0.0,-6100.0,0.0,0.0,-5000.0,-700.0,-3600.0,-3200.0,-900.0,0.0,0.0,0.0,-3200.0,0.0,0.0,0.0,-2400.0,0.0,0.0,0.0],"ts2S":[null,null,null,-6.3,null,null,null,-7.0,null,null,null,-5.8,-7.8,-4.0,-4.4,-13.5,null,null,-22.5,null,null,null,-7.1,null,null,null,-11.4,null,-3.8,-0.5,-16.1,-1.7,null,-10.7,null,null,null,-6.0,null,null,null,-15.5,null,null,-5.9,-16.1,-2.1,-8.7,-7.8,null,null,null,-3.8,null,null,null,-5.9,null,null,null,-13.6,-6.3,-9.4,-6.5,null,null,null,-5.9,null,null,null,-1.3,-10.7,-5.9,-9.6,-16.1,null,null,null,-1.2,null,null,-13.8,null,null,null,-10.6,null,-6.0,-5.1,-19.3,-8.0,null,null,-7.8,null,null,-5.9,null,null,null,-5.1,null,null,-15.5,-19.3,-9.5,-9.0,null,-10.6,null,null,-4.0,null,null,null,-0.5,null,null,null,-16.1,-10.6,-18.7,-16.9,-6.3,null,null,null,null,null,null,-4.7,-22.5,-13.8,-11.1,-16.1,null,null,null,-2.7,null,null,null,-9.8,null,null,-11.1,null,-7.1,-10.6,-19.3,-13.5,null,null,-19.2,null,null,null,-16.1,null,null,-9.6,null,null,-11.4,-19.3,-19.2,-15.9,null,-9.5,null,null,null,-18.7,null,null,-4.4,null,null,null,-16.1,-7.8,-16.1,-21.2,-2.1,null,null,null,-9.4,null,null,null,-6.3,-5.9,-4.7,-14.2,null,null,null,-6.3,null,null,null,-10.5,null,null,null,-8.9,-7.0,-1.3,-16.1,-6.3,null,null,-13.5,null,null,null,-15.9,null,null,null,-21.2,null,-5.8,-16.1,-2.7,-10.5,null,-8.0,null,null,null,-9.0,null,null,null,-16.9,null,null,-13.5,-1.2,-9.8,-8.9,-1.7,null,null,null,-8.7,null,null,null,-6.5,null,null,null],"loopH":[[null,0.0,null],[null,0.0,null],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0],[0.0,0.0,0.0]],"loopS":[[-1.0,-12.89,-1.0],[-1.0,-9.35,-1.0],[-10.31,-9.99,-11.28],[-11.6,-10.31,-11.28],[-12.89,-10.64,-10.64],[-14.18,-11.28,-12.89],[-14.83,-11.92,-13.54],[-15.47,-12.57,-13.86],[-15.79,-13.21,-14.5],[-15.79,-13.86,-14.83],[-16.26,-14.32,-15.29],[-16.76,-14.5,-16.12],[-17.15,-14.89,-16.5],[-17.41,-15.47,-16.44],[-17.74,-15.81,-16.77],[-18.05,-16.12,-17.08],[-18.34,-16.41,-17.38],[-18.7,-16.76,-17.73],[-18.96,-17.02,-17.99],[-19.02,-17.08,-18.37],[-19.25,-17.32,-18.61],[-19.48,-17.55,-18.84],[-19.7,-17.76,-19.05],[-19.9,-17.97,-19.26],[-20.31,-18.05,-19.66],[-20.5,-18.24,-19.85],[-20.68,-18.42,-20.04],[-20.86,-18.6,-20.21],[-21.03,-18.77,-20.38],[-21.28,-19.02,-20.31]]};
const IDX = { A: 0, C: 1, G: 2, T: 3 };
const R = 1.9872, T37 = 310.15, INF = 1e9;
const wc = (x, y) => (x === 'A' && y === 'T') || (x === 'T' && y === 'A') || (x === 'G' && y === 'C') || (x === 'C' && y === 'G');
const k4 = (a, b, c, d) => ((IDX[a] * 4 + IDX[b]) * 4 + IDX[c]) * 4 + IDX[d];
const k3 = (a, b, c) => (IDX[a] * 4 + IDX[b]) * 4 + IDX[c];
function val(H, S, i) { const h = H[i], s = S[i]; return h == null || s == null ? null : [h, s]; }
const stack = (a, b, c, d) => val(P.stackH, P.stackS, k4(a, b, c, d));       // 5'ab3'/3'cd5', a·c and b·d paired
const stackMM = (a, b, c, d) => val(P.mmH, P.mmS, k4(a, b, c, d));           // one of the two pairs mismatched
const tmm = (a, b, c, d) => val(P.tsH, P.tsS, k4(a, b, c, d));               // terminal mismatch beyond pair a·c
const tmmHp = (a, b, c, d) => val(P.ts2H, P.ts2S, k4(a, b, c, d));           // first mismatch inside a hairpin loop
const dangle3 = (a, b, c) => val(P.danH, P.danS, k3(a, b, c));               // pair a·c, b dangles 3' of a
const dangle5 = (a, c, d) => val(P.danH, P.danS, 64 + k3(a, c, d));          // pair a·c, d dangles 5' of c
const atPen = (x, y) => ((x === 'A' && y === 'T') || (x === 'T' && y === 'A')) ? [2200, 6.9] : [0, 0];
function loop(kind, n) { // kind 0 internal, 1 bulge, 2 hairpin; dH, dS (entropy extrapolated past 30)
  if (n > 30) { const s = P.loopS[29][kind]; return [0, s - 2.44 * R * Math.log(n / 30)]; }
  const h = P.loopH[n - 1][kind], s = P.loopS[n - 1][kind];
  return h == null || s == null ? null : [h, s];
}
function saltS(c) {
  let mg = +c.mg || 0, d = +c.dntp || 0; if (mg <= 0) d = mg; if (mg < d) mg = d;
  return 0.368 * Math.log(((+c.na || 0) + 120 * Math.sqrt(Math.max(0, mg - d))) / 1000);
}
// end term for a helix end with pair x (top) · z (bottom), y = top's next base 3' of x, w = bottom's next base 5' of z
function endTerm(x, y, z, w) {
  // most stable of: nothing, terminal mismatch, 3' dangle, 5' dangle
  const opts = [[0, 0]];
  if (y && w) { const t = tmm(x, y, z, w); if (t) opts.push(t); }
  if (y) { const t = dangle3(x, y, z); if (t) opts.push(t); }
  if (w) { const t = dangle5(x, z, w); if (t) opts.push(t); }
  const r = opts.reduce((p, q) => (q[0] - T37 * q[1] < p[0] - T37 * p[1] ? q : p)), a = atPen(x, z);
  return [r[0] + a[0], r[1] + a[1]];
}
const add = (st, d, np = 0) => (d ? { h: st.h + d[0], s: st.s + d[1], np: st.np + np } : null);
const G = (st, sc) => st.h - T37 * (st.s + Math.max(0, st.np - 1) * sc);
function better(a, b, sc) { return !a ? b : !b ? a : (G(b, sc) < G(a, sc) ? b : a); }

// Loop closed by outer pair (i,j) and inner pair (k,l): s1 runs i->k on the top, s2 runs l->j on the bottom.
// t(x) top base, u(y) bottom base; inner pair top base t(k) with bottom u(l).
function interior(ti, tk, tnext, tprev, uj, ul, unext, uprev, n1, n2) {
  // ti·uj outer pair; tnext = base after ti on top, uprev = base before uj on bottom (toward the loop)
  // tk·ul inner pair; tprev = base before tk on top, unext = base after ul on bottom (toward the loop)
  if (n1 === 0 && n2 === 0) return stack(ti, tk, uj, ul);
  if (n1 === 0 || n2 === 0) {
    const b = n1 + n2, L = loop(1, b); if (!L) return null;
    if (b === 1) { const st = stack(ti, tk, uj, ul); return st ? [L[0] + st[0], L[1] + st[1]] : null; }
    const a1 = atPen(ti, uj), a2 = atPen(tk, ul);
    return [L[0] + a1[0] + a2[0], L[1] + a1[1] + a2[1]];
  }
  if (n1 === 1 && n2 === 1) {
    const m1 = stackMM(ti, tnext, uj, uprev), m2 = stackMM(ul, unext, tk, tprev);
    return m1 && m2 ? [m1[0] + m2[0], m1[1] + m2[1]] : null;
  }
  const L = loop(0, n1 + n2); if (!L) return null;
  const asym = Math.abs(n1 - n2) * -300 / T37;               // +0.3 kcal/mol per unit of asymmetry
  let h = L[0], s = L[1] + asym;
  if (n1 === 1 || n2 === 1) { const a1 = atPen(ti, uj), a2 = atPen(tk, ul); h += a1[0] + a2[0]; s += a1[1] + a2[1]; }
  else {
    const m1 = tmm(ti, tnext, uj, uprev), m2 = tmm(ul, unext, tk, tprev);
    if (m1) { h += m1[0]; s += m1[1]; } if (m2) { h += m2[0]; s += m2[1]; }
  }
  return [h, s];
}

function hairpinLoop(s, i, j) {
  const n = j - i - 1; if (n < 3) return null;
  const L = loop(2, n); if (!L) return null;
  let h = L[0], S = L[1];
  if (n === 3) {
    const a = atPen(s[i], s[j]); h += a[0]; S += a[1];
  } else {
    const m = tmmHp(s[i], s[i + 1], s[j], s[j - 1]); if (m) { h += m[0]; S += m[1]; }
  }
  return [h, S];
}

function finish(best, c, rc, structure) {
  if (!best) return { tm: 0, dg: 0, dh: 0, ds: 0, found: false };
  const sc = saltS(c), sS = best.s + Math.max(0, best.np - 1) * sc;
  const tm = best.h / (sS + rc) - 273.15, dg = (best.h - T37 * sS) / 1000;
  if (!(dg < 0) && !(tm > 0)) return { tm: 0, dg: 0, dh: 0, ds: 0, found: false };
  return { tm, dg, dh: best.h / 1000, ds: sS, pairs: best.np, found: true, structure };
}

// Most stable hairpin (one or more stem-loops) of s, 5'->3'.
function hairpinTh(s, c) {
  s = s.toUpperCase(); const n = s.length, sc = saltS(c), MAXL = 30;
  const V = Array.from({ length: n }, () => new Array(n).fill(null));
  for (let d = 4; d < n; d++) for (let i = 0; i + d < n; i++) {
    const j = i + d; if (!wc(s[i], s[j])) continue;
    let b = null; const hl = hairpinLoop(s, i, j); if (hl) b = { h: hl[0], s: hl[1], np: 1 };
    for (let k = i + 1; k < j - 4 && k - i - 1 <= MAXL; k++) for (let l = j - 1; l > k + 3; l--) {
      const n1 = k - i - 1, n2 = j - l - 1; if (n1 + n2 > MAXL) break;
      const inner = V[k][l]; if (!inner) continue;
      const e = interior(s[i], s[k], s[i + 1], s[k - 1], s[j], s[l], s[l + 1], s[j - 1], n1, n2);
      if (e) b = better(b, add(inner, e, 1), sc);
    }
    V[i][j] = b;
  }
  // exterior: chain of stem-loops
  const W = new Array(n + 1).fill(null); W[0] = { h: 0, s: 0, np: 0 };
  for (let j = 1; j <= n; j++) {
    let b = W[j - 1];
    for (let i = 0; i < j - 4; i++) {
      const v = V[i][j - 1]; if (!v || !W[i]) continue;
      const e = endTerm(s[j - 1], s[j] || '', s[i], i > 0 ? s[i - 1] : '');
      const cand = add({ h: W[i].h + v.h, s: W[i].s + v.s, np: W[i].np + v.np }, e);
      if (G(cand, sc) < 0) b = better(b, cand, sc);
    }
    W[j] = b;
  }
  const best = W[n] && W[n].np > 0 ? W[n] : null;
  return finish(best, c, 0);
}

// Most stable duplex of a with b (both 5'->3'), antiparallel. end3: only structures that pair a's 3'-terminal base.
function duplexTh(a, b, c, opt = {}) {
  a = a.toUpperCase(); b = b.toUpperCase();
  const la = a.length, lb = b.length, sc = saltS(c), MAXL = 12; // dimer loops up to 12 nt: faster, same calls in tests
  const self = a === b, ct = (+c.oligo || 50) * 1e-9, rc = R * Math.log(self ? ct : ct / 4);
  const D = Array.from({ length: la }, () => new Array(lb).fill(null));
  let best = null, best3 = null;
  for (let i = 0; i < la; i++) for (let j = lb - 1; j >= 0; j--) {
    if (!wc(a[i], b[j])) continue;
    // start a helix here: initiation + left end (top a, bottom b reversed: outside neighbours a[i-1], b[j+1])
    const e0 = endTerm(b[j], j + 1 < lb ? b[j + 1] : '', a[i], i > 0 ? a[i - 1] : '');
    let st = { h: 200 + e0[0], s: -5.7 + e0[1], np: 1 };
    for (let k = i - 1; k >= 0 && i - k - 1 <= MAXL; k--) for (let l = j + 1; l < lb; l++) {
      const n1 = i - k - 1, n2 = l - j - 1; if (n1 + n2 > MAXL) break;
      const prev = D[k][l]; if (!prev) continue;
      // outer pair a[k]·b[l], inner pair a[i]·b[j]
      const e = interior(a[k], a[i], a[k + 1], a[i - 1], b[l], b[j], b[j + 1], b[l - 1], n1, n2);
      if (e) st = better(st, add(prev, e, 1), sc);
    }
    D[i][j] = st;
    const e1 = endTerm(a[i], i + 1 < la ? a[i + 1] : '', b[j], j > 0 ? b[j - 1] : '');
    const fin = add(st, e1);
    if (fin.np >= 2) best = better(best, fin, sc);
    if (i === la - 1) best3 = better(best3, fin, sc);   // pairs a's 3'-terminal base
  }
  const any = finish(best, c, rc), end3 = finish(best3, c, rc);
  if (opt.both) return { any, end3 };
  return opt.end3 ? end3 : any;
}

return { hairpinTh, duplexTh };
})();

const STRUCT_TM_MAX = 47, STRUCT_TM_WARN = 40; // °C; 47 °C is Primer3's default limit for hairpins and dimers
const thOut = r => (r.found ? { dg: r.dg, tm: r.tm } : { dg: 0, tm: 0 });
function hairpinInfo(s, c = DEF_COND) { return thOut(TH.hairpinTh(s, c)); }
function hairpin(s, c = DEF_COND) { return hairpinInfo(s, c).dg; }
// Duplex of a with b: any alignment (dg, tm) and alignments that pair a 3'-terminal base (dg3, tm3).
function dimer(a, b, c = DEF_COND) {
  const r1 = TH.duplexTh(a, b, c, { both: true }), r2 = a === b ? r1 : TH.duplexTh(b, a, c, { both: true });
  const x = thOut(r1.any.dg <= r2.any.dg ? r1.any : r2.any), e1 = thOut(r1.end3), e2 = thOut(r2.end3);
  return { dg: x.dg, tm: x.tm, dg3: Math.min(e1.dg, e2.dg), tm3: Math.max(e1.tm, e2.tm) };
}
const tmStatus = t => (t > STRUCT_TM_MAX ? 'fail' : t > STRUCT_TM_WARN ? 'warn' : 'pass');
const structPen = t => Math.max(0, t - STRUCT_TM_WARN) * 0.08;   // soft preference against structures near the limit
const structVal = (t, g) => (t > 0 ? `Tm ${f1(t)} °C, ΔG ${f1(g)} kcal/mol` : 'none found');

function endStability(s, c = DEF_COND) {
  const t = s.slice(-5), st = saltTermFor(c); let g = 1.96;
  for (let i = 0; i < t.length - 1; i++) g += stackDG(t[i], t[i + 1], st);
  return g;
}
function longestRun(s) { let m = 1, r = 1; for (let i = 1; i < s.length; i++) { r = s[i] === s[i - 1] ? r + 1 : 1; if (r > m) m = r; } return m; }
function dinucRepeat(s) {
  let m = 0;
  for (let i = 0; i + 3 < s.length; i++) {
    if (s[i] === s[i + 1]) continue;
    let k = 1; while (s.substr(i + 2 * k, 2) === s.substr(i, 2)) k++;
    if (k > m) m = k;
  }
  return m;
}
function productTm(seq, c = DEF_COND) {
  const na = naEq(c) / 1000;
  return 81.5 + 16.6 * Math.log10(na) + 0.41 * gc(seq) - 600 / seq.length;
}

const DEF_RULES = { lenMin: 18, lenMax: 25, lenOpt: 20, tmMin: 55, tmMax: 65, tmOpt: 60, gcMin: 40, gcMax: 60, tmDiff: 2, clamp: true };
const f1 = x => (Math.round(x * 10) / 10).toFixed(1);

// Full analysis of one oligo with plain-language checks.
function analyze(seq, rules = DEF_RULES, c = DEF_COND, opt = {}) {
  seq = seq.toUpperCase();
  const hp = hairpinInfo(seq, c), sd = dimer(seq, seq, c);
  const r = { seq, len: seq.length, tm: tm(seq, c), gc: gc(seq), hairpin: hp.dg, hairpinTm: hp.tm };
  r.selfDimer = sd.dg; r.selfDimerTm = sd.tm; r.selfDimer3 = sd.dg3; r.selfDimer3Tm = sd.tm3;
  r.endDG = endStability(seq, c); r.run = longestRun(seq); r.repeat = dinucRepeat(seq);
  const last5 = seq.slice(-5), gc5 = (last5.match(/[GC]/g) || []).length, endGC = /[GC]/.test(seq.slice(-1));
  r.gc5 = gc5;
  const ck = [];
  const add = (id, label, status, value, why) => ck.push({ id, label, status, value, why });
  const L = opt.lenRange || [rules.lenMin, rules.lenMax], T = opt.tmRange || [rules.tmMin, rules.tmMax];
  add('len', 'Length', r.len >= L[0] && r.len <= L[1] ? 'pass' : 'fail', r.len + ' nt',
    `Aim for ${L[0]}–${L[1]} nt. Shorter primers bind less specifically; longer ones anneal slowly and cost more.`);
  add('tm', 'Melting temperature (Tm)', r.tm >= T[0] && r.tm <= T[1] ? 'pass' : (r.tm >= T[0] - 2 && r.tm <= T[1] + 2 ? 'warn' : 'fail'), f1(r.tm) + ' °C',
    `Tm is where half the primer is bound to its target. ${T[0]}–${T[1]} °C lets you anneal at about 3–5 °C below it with good specificity.`);
  if (!opt.skipGC) add('gc', 'GC content', r.gc >= rules.gcMin && r.gc <= rules.gcMax ? 'pass' : (r.gc >= rules.gcMin - 5 && r.gc <= rules.gcMax + 5 ? 'warn' : 'fail'), f1(r.gc) + ' %',
    `G·C pairs have three hydrogen bonds, A·T two. ${rules.gcMin}–${rules.gcMax}% gives balanced, specific binding.`);
  if (opt.clamp !== false && rules.clamp) {
    const st = endGC && gc5 <= 3 ? 'pass' : (gc5 > 3 ? 'warn' : (gc5 >= 1 ? 'warn' : 'fail'));
    add('clamp', 'GC clamp at 3′ end', st, `ends in ${seq.slice(-1)}, ${gc5} G/C in last 5`,
      'A G or C at the 3′ end helps the polymerase start, but more than 3 G/C in the last 5 bases makes the end "sticky" and can prime from wrong sites.');
  }
  add('hairpin', 'Hairpin', tmStatus(r.hairpinTm), structVal(r.hairpinTm, r.hairpin),
    `A hairpin forms when the primer folds back on itself. The Tm is where half the primers are folded; above ${STRUCT_TM_MAX} °C (Primer3's default limit) the fold competes with template binding.`);
  add('self', 'Self-dimer', tmStatus(r.selfDimerTm), structVal(r.selfDimerTm, r.selfDimer),
    `Two copies of the same primer can pair with each other. A dimer Tm above ${STRUCT_TM_MAX} °C means they pair strongly enough to compete with the template.`);
  add('self3', 'Self-dimer at 3′ end', tmStatus(r.selfDimer3Tm), structVal(r.selfDimer3Tm, r.selfDimer3),
    'If the 3′ ends pair, the polymerase can extend them into "primer-dimer", a short junk product that steals reagents and shows up in SYBR melt curves.');
  add('run', 'Base runs and repeats', r.run >= 5 || r.repeat >= 5 ? 'fail' : (r.run === 4 || r.repeat === 4 ? 'warn' : 'pass'),
    `longest run ${r.run}, dinucleotide repeat ×${r.repeat}`,
    'Runs like AAAAA or repeats like ATATAT can slip along the template and bind out of register. Keep runs below 4.');
  add('end', '3′ end stability', r.endDG >= -9 ? 'pass' : 'warn', f1(r.endDG) + ' kcal/mol (last 5)',
    'A very stable 3′ end (ΔG below −9 kcal/mol for the last 5 bases) can start extension even when the rest of the primer is mismatched.');
  r.checks = ck;
  r.status = ck.some(x => x.status === 'fail') ? 'fail' : ck.some(x => x.status === 'warn') ? 'warn' : 'pass';
  return r;
}

function pairChecks(fa, ra, rules, c) {
  const cd = dimer(fa.seq, ra.seq, c), dTm = Math.abs(fa.tm - ra.tm), out = [];
  out.push({ id: 'dtm', label: 'Tm difference', status: dTm <= rules.tmDiff ? 'pass' : dTm <= rules.tmDiff + 2 ? 'warn' : 'fail', value: f1(dTm) + ' °C',
    why: `Both primers share one annealing temperature, so their Tm values should be within ${rules.tmDiff} °C of each other.` });
  out.push({ id: 'cross', label: 'Primer-dimer (F × R)', status: tmStatus(cd.tm), value: structVal(cd.tm, cd.dg),
    why: 'The forward and reverse primer must not pair with each other.' });
  out.push({ id: 'cross3', label: 'Primer-dimer at 3′ ends', status: tmStatus(cd.tm3), value: structVal(cd.tm3, cd.dg3),
    why: 'Pairing that includes a 3′ end can be extended into primer-dimer artefacts.' });
  return { checks: out, dTm, cross: cd };
}

// Count other binding sites for the last 10 bases of a primer, both strands.
function offTargets(primer, tpl, ownPos) {
  const k = primer.slice(-10), krc = rc(k); let n = 0;
  for (let i = tpl.indexOf(k); i >= 0; i = tpl.indexOf(k, i + 1)) if (i !== ownPos) n++;
  for (let i = tpl.indexOf(krc); i >= 0; i = tpl.indexOf(krc, i + 1)) if (i !== ownPos) n++;
  return n;
}

/* ---------- input parsing ---------- */
function cleanSeq(t) { return t.toUpperCase().replace(/U/g, 'T').replace(/[^A-Z]/g, ''); }
function parseInput(text) {
  const t = (text || '').trim(), out = { seq: '', name: '', kind: 'empty', exons: [], cdsStart: null, variant: null, range: null, notes: [] };
  if (!t) return out;
  if (t[0] === '{' || /"refsnp_id"/.test(t)) {
    try { const a = t.indexOf('{'), b = t.lastIndexOf('}'); const j = JSON.parse(t.slice(a, b + 1)); out.kind = 'dbsnp'; out.snp = parseDbSnp(j); return out; }
    catch (e) { out.kind = 'error'; out.notes.push('This looks like JSON but could not be read. Copy the whole dbSNP page text again.'); return out; }
  }
  if (/^LOCUS\s/m.test(t) && /^ORIGIN/m.test(t)) {
    out.kind = 'genbank';
    const ver = t.match(/^VERSION\s+(\S+)/m), def = t.match(/^DEFINITION\s+([\s\S]*?)\n(?=\S)/m);
    out.name = (ver ? ver[1] : '') + (def ? ' ' + def[1].replace(/\s+/g, ' ').trim() : '');
    out.seq = cleanSeq(t.split(/^ORIGIN.*$/m)[1].replace(/\/\//g, '').replace(/\d/g, ''));
    const feat = (t.split(/^FEATURES.*$/m)[1] || '').split(/^ORIGIN/m)[0];
    const re = /^ {5}(\S+)\s+([^\n]+(?:\n {21}(?!\/)[^\n]+)*)/gm; let m;
    while ((m = re.exec(feat))) {
      const key = m[1], loc = m[2].replace(/\s+/g, '');
      if (key === 'exon') { const r = loc.match(/<?(\d+)\.\.>?(\d+)/); if (r && !/complement/.test(loc)) out.exons.push({ start: +r[1], end: +r[2] }); }
      if (key === 'CDS' && out.cdsStart === null) { const r = loc.match(/(\d+)\.\./); if (r && !/complement/.test(loc)) out.cdsStart = +r[1]; }
    }
    out.exons.sort((a, b) => a.start - b.start);
    return out;
  }
  if (t[0] === '>') {
    const lines = t.split(/\r?\n/); out.kind = 'fasta'; out.name = lines[0].slice(1).trim();
    const body = [];
    for (let i = 1; i < lines.length; i++) { if (lines[i][0] === '>') { out.notes.push('Only the first sequence in the FASTA text was used.'); break; } body.push(lines[i]); }
    const r = out.name.match(/^(\S+?):c?(\d+)-(\d+)/); if (r) out.range = { acc: r[1], start: +r[2], end: +r[3] };
    return withBrackets(body.join(''), out);
  }
  out.kind = 'plain';
  return withBrackets(t, out);
}
function withBrackets(body, out) {
  const m = body.match(/\[\s*([ACGTU-]+)\s*((?:\/\s*[ACGTU-]+\s*)+)\]/i);
  if (m) {
    const before = cleanSeq(body.slice(0, m.index)), after = cleanSeq(body.slice(m.index + m[0].length));
    const a1 = m[1].toUpperCase().replace(/U/g, 'T'), alts = m[2].split('/').map(z => z.trim().toUpperCase().replace(/U/g, 'T')).filter(Boolean), a2 = alts[0];
    out.seq = before + a1.replace(/-/g, '') + after;
    const rsn = (out.name || '').match(/\brs\d+/);
    out.variant = { pos: before.length + 1, ref: a1, alt: a2, label: rsn ? rsn[0] : `${a1}/${alts.join('/')} from brackets`, from: 'brackets' };
    if (alts.length > 1) out.variant.alts = alts;
  } else out.seq = cleanSeq(body.replace(/\d/g, ''));
  const bad = out.seq.replace(/[ACGT]/g, '');
  if (bad.length) out.notes.push(`${bad.length} non-ACGT letters (such as N) were kept; primers will avoid them.`);
  return out;
}
function parseDbSnp(j) {
  const id = 'rs' + j.refsnp_id, psd = j.primary_snapshot_data;
  if (!psd) throw new Error('no snapshot');
  const pls = psd.placements_with_allele || [];
  const pl = pls.find(p => p.is_ptlp) || pls.find(p => /^NC_/.test(p.seq_id)) || pls[0];
  const spdi = pl.alleles.map(a => a.allele.spdi);
  const ref = spdi[0].deleted_sequence, alts = [...new Set(spdi.filter(s => s.inserted_sequence !== s.deleted_sequence).map(s => s.inserted_sequence))];
  let asm = '', gene = '';
  try { asm = pl.placement_annot.seq_id_traits_by_assembly[0].assembly_name; } catch (e) {}
  try { gene = psd.allele_annotations[0].assembly_annotation[0].genes[0].locus; } catch (e) {}
  return { id, acc: spdi[0].seq_id, pos: spdi[0].position + 1, ref, alts, type: psd.variant_type || '', asm, gene };
}
function parseMutation(str, seq, cdsStart) {
  const s = (str || '').trim().replace(/\s+/g, '');
  if (!s) return null;
  if (/^p\./i.test(s)) return { error: 'Protein (p.) notation can’t be placed on DNA. Use the c. change, for example c.215C>G.' };
  if (/^rs\d+$/i.test(s)) return { error: 'That is an rsID. Use the “rsID” box above to load its flanking sequence.' };
  if (/^c\.[-*]?\d+[+-]\d+/i.test(s)) return { error: 'Intronic positions (like c.123+5) need a genomic sequence. Paste the genomic region and give the change as a position, for example 512G>A.' };
  let m, pos, ref, alt, label = s;
  if ((m = s.match(/^c\.(-?\d+)([ACGT]+)>([ACGT]+)$/i))) {
    if (!cdsStart) return { error: 'c. numbering counts from the A of the start codon. Paste a GenBank record with a CDS, or enter where the coding sequence starts.' };
    const n = +m[1]; pos = n > 0 ? cdsStart + n - 1 : cdsStart + n; ref = m[2]; alt = m[3];
  } else if ((m = s.match(/^(?:[gnm]\.)?(\d+)([ACGT]+)>([ACGT]+)$/i))) { pos = +m[1]; ref = m[2]; alt = m[3]; }
  else if ((m = s.match(/^([ACGT])(\d+)([ACGT])$/i))) { pos = +m[2]; ref = m[1]; alt = m[3]; }
  else return { error: 'Use a form like c.215C>G, 512G>A or G512A. Only substitutions are supported.' };
  ref = ref.toUpperCase(); alt = alt.toUpperCase();
  if (pos < 1 || pos > seq.length) return { error: `Position ${pos} is outside the sequence (1–${seq.length}).` };
  const here = seq.substr(pos - 1, ref.length);
  const v = { pos, ref, alt, label, from: 'mutation' };
  if (here !== ref) v.warn = `The sequence has ${here} at position ${pos}, not ${ref}. Check the numbering or the sequence version.`;
  return v;
}

/* ---------- design ---------- */
function candidates(seq, strand, rules, c, opt) {
  const L0 = opt.lenRange ? opt.lenRange[0] : rules.lenMin, L1 = opt.lenRange ? opt.lenRange[1] : rules.lenMax;
  const T0 = (opt.tmRange || [rules.tmMin, rules.tmMax])[0], T1 = (opt.tmRange || [rules.tmMin, rules.tmMax])[1];
  const relax = !!opt.relax, out = [], n = seq.length;
  const lo = Math.max(0, opt.from || 0), hi = Math.min(n, opt.to == null ? n : opt.to);
  for (let i = lo; i < hi; i++) {
    for (let L = L0; L <= L1; L++) {
      if (i + L > hi) break;
      const site = seq.substr(i, L);
      if (/[^ACGT]/.test(site)) continue;
      if (opt.avoid && opt.avoid.some(p => p >= i && p < i + L)) continue;
      const p = strand > 0 ? site : rc(site);
      const g = gc(p);
      if (relax ? (g < 25 || g > 75) : (g < rules.gcMin || g > rules.gcMax)) continue;
      const t = tm(p, c);
      if (relax ? (t < T0 - 4 || t > T1 + 4) : (t < T0 || t > T1)) continue;
      const run = longestRun(p);
      if (!relax && run >= 5) continue;
      const g5 = (p.slice(-5).match(/[GC]/g) || []).length, endGC = /[GC]/.test(p.slice(-1));
      if (!relax && rules.clamp && opt.clamp !== false && !(g5 >= 1 && g5 <= 3)) continue;
      const pen = Math.abs(t - rules.tmOpt) + 0.5 * Math.abs(L - rules.lenOpt) + 0.1 * Math.abs(g - 50) + (endGC ? 0 : 1) + (run === 4 ? 1 : 0);
      out.push({ seq: p, start: i, end: i + L - 1, strand, tm: t, gc: g, pen });
    }
  }
  out.sort((a, b) => a.pen - b.pen);
  // structure checks on the best part of the list
  const keep = [];
  for (const k of out) {
    if (keep.length >= (opt.limit || 400)) break;
    const hi = hairpinInfo(k.seq, c), sd = dimer(k.seq, k.seq, c);
    if (!relax && (hi.tm > STRUCT_TM_MAX || sd.tm > STRUCT_TM_MAX || sd.tm3 > STRUCT_TM_MAX)) continue;
    k.hp = hi.dg; k.hpTm = hi.tm; k.sd = sd;
    k.pen += structPen(hi.tm) + structPen(sd.tm) * 0.5 + structPen(sd.tm3);
    keep.push(k);
  }
  keep.sort((a, b) => a.pen - b.pen);
  return keep;
}

function spansJunction(p, J) {
  // J: 0-based index of last base of an exon; boundary between J and J+1
  if (!(p.start <= J && p.end > J)) return false;
  const left = J - p.start + 1, right = p.end - J;
  return p.strand > 0 ? (left >= 7 && right >= 4) : (left >= 4 && right >= 7);
}

function designPairs(seq, o) {
  const { rules, cond, sizeMin, sizeMax } = o, relax = !!o.relax;
  const avoid = o.variant ? range(o.variant.pos - 1, o.variant.ref.length) : null;
  const F = candidates(seq, 1, rules, cond, { relax, avoid, limit: 500 });
  const R = candidates(seq, -1, rules, cond, { relax, avoid, limit: 500 });
  const juncs = (o.junctions || []);
  const pairs = [];
  for (const f of F) {
    for (const r of R) {
      if (r.start <= f.end) continue;
      const size = r.end - f.start + 1;
      if (size < sizeMin || size > sizeMax) continue;
      if (o.include) { const [a, b] = o.include; if (!(f.end < a - o.margin && r.start > b + o.margin)) continue; }
      let jn = null;
      if (o.rt === 'span') {
        const jf = juncs.find(J => spansJunction(f, J)), jr = juncs.find(J => spansJunction(r, J));
        if (jf == null && jr == null) continue;
        jn = jf != null ? { primer: 'F', J: jf } : { primer: 'R', J: jr };
      } else if (o.rt === 'flank') {
        const J = juncs.find(J => J >= f.end && J < r.start);
        if (J == null) continue;
        jn = { primer: 'between', J };
      }
      const dTm = Math.abs(f.tm - r.tm);
      if (!relax && dTm > rules.tmDiff) continue;
      let pen = f.pen + r.pen + 1.5 * dTm;
      if (o.sizeOpt) pen += Math.abs(size - o.sizeOpt) / 50;
      pairs.push({ f, r, size, dTm, pen, jn });
    }
  }
  pairs.sort((a, b) => a.pen - b.pen);
  const out = [], used = new Map();
  for (const p of pairs.slice(0, 400)) {
    if (out.length >= (o.n || 5)) break;
    const kf = 'F' + p.f.start + ':' + p.f.end, kr = 'R' + p.r.start + ':' + p.r.end;
    if ((used.get(kf) || 0) >= 2 || (used.get(kr) || 0) >= 2) continue;
    const cd = dimer(p.f.seq, p.r.seq, cond);
    if (!relax && (cd.tm > STRUCT_TM_MAX || cd.tm3 > STRUCT_TM_MAX)) continue;
    p.pen += structPen(cd.tm) * 0.5 + structPen(cd.tm3);
    if (o.probe) { p.probe = designProbe(seq, p, rules, cond, o); if (!p.probe && !relax) continue; }
    used.set(kf, (used.get(kf) || 0) + 1); used.set(kr, (used.get(kr) || 0) + 1);
    out.push(p);
  }
  return out;
}
function range(a, n) { const r = []; for (let i = 0; i < n; i++) r.push(a + i); return r; }

function designProbe(seq, p, rules, cond, o) {
  const meanTm = (p.f.tm + p.r.tm) / 2, lo = p.f.end + 1, hi = p.r.start - 1;
  let best = null;
  for (let i = lo; i <= hi; i++) {
    for (let L = 18; L <= 30; L++) {
      if (i + L - 1 > hi) break;
      const site = seq.substr(i, L);
      if (/[^ACGT]/.test(site)) continue;
      if (o.variant && o.variant.pos - 1 >= i && o.variant.pos - 1 < i + L) continue;
      // choose the strand with more C than G
      const nC = (site.match(/C/g) || []).length, nG = (site.match(/G/g) || []).length;
      let s = nG > nC ? rc(site) : site, strand = nG > nC ? -1 : 1;
      if (s[0] === 'G') { const alt = rc(s); if (alt[0] !== 'G') { s = alt; strand = -strand; } else continue; }
      const g = gc(s); if (g < 30 || g > 80) continue;
      if (/GGGG/.test(s) || longestRun(s) >= 5) continue;
      const t = tm(s, cond);
      if (t < meanTm + 6 || t > meanTm + 12) continue;
      const hi = hairpinInfo(s, cond); if (hi.tm > STRUCT_TM_MAX) continue;
      const hp = hi.dg;
      let pen = Math.abs(t - (meanTm + 8.5)) + (i - lo) * 0.05 + Math.abs(L - 24) * 0.1 + structPen(hi.tm);
      const gaps = [i - p.f.end - 1];
      let jn = null;
      if (o.junctions && o.junctions.length && o.rt) {
        const pr = { start: i, end: i + L - 1, strand: 1 };
        jn = o.junctions.find(J => J >= i + 4 && J <= i + L - 5);
        if (jn != null) pen -= 2;
        void pr;
      }
      const cd1 = dimer(s, p.f.seq, cond), cd2 = dimer(s, p.r.seq, cond);
      if (cd1.tm > STRUCT_TM_MAX || cd2.tm > STRUCT_TM_MAX) continue;
      if (!best || pen < best.pen) best = { seq: s, start: i, end: i + L - 1, strand, tm: t, gc: g, hp, pen, gap: gaps[0], junction: jn };
    }
  }
  return best;
}

/* T-ARMS-PCR: 2 outer primers + 2 allele-specific inner primers, each with an
   extra deliberate mismatch near the 3' end (Ye et al. 2001, Nucleic Acids Res 29:e88). */
function mmClass(p, q) {
  if (p === q) return 'medium';
  const k = [p, q].sort().join('');
  if (k === 'AG' || k === 'CT') return 'strong';
  if (k === 'AC' || k === 'GT') return 'weak';
  return 'match';
}
const PARTNER = { strong: { A: 'G', G: 'A', C: 'T', T: 'C' }, weak: { A: 'C', C: 'A', G: 'T', T: 'G' } };
function mmBase(q, cls) { return cls === 'medium' ? q : PARTNER[cls][q]; }
const EXTRA = { strong: 'weak', medium: 'medium', weak: 'strong' };

function innerPrimer(seq, v0, allele, other, dir, mmPos, Lr, rules, cond) {
  // returns best inner primer for one allele; dir 1 = forward (3' end at SNP from the left)
  const opts = [];
  for (let L = Lr[0]; L <= Lr[1]; L++) {
    let top, mmIdx;
    if (dir > 0) { const s = v0 - L + 1; if (s < 0) continue; top = seq.substr(s, L - 1) + allele; mmIdx = L - 1 - mmPos; }
    else { if (v0 + L > seq.length) continue; top = allele + seq.substr(v0 + 1, L - 1); mmIdx = mmPos; }
    if (/[^ACGT]/.test(top)) continue;
    const matchSeq = dir > 0 ? top : rc(top); // perfect-match primer, 5'->3'
    // terminal mismatch vs the other allele template
    const pT = dir > 0 ? allele : comp(allele), qT = dir > 0 ? comp(other) : other;
    const termCls = mmClass(pT, qT), extraCls = EXTRA[termCls];
    // extra mismatch: template base faced by the primer at the -mmPos position
    const topBase = top[mmIdx], q = dir > 0 ? comp(topBase) : topBase;
    const pBase = mmBase(q, extraCls);
    const newTop = top.slice(0, mmIdx) + (dir > 0 ? pBase : comp(pBase)) + top.slice(mmIdx + 1);
    let primer = dir > 0 ? newTop : rc(newTop);
    const mmAt = primer.length - 1 - mmPos; // index in primer of mismatch
    const t = tm(matchSeq, cond), hi = hairpinInfo(primer, cond), hp = hi.dg, sd = dimer(primer, primer, cond);
    const pen = Math.abs(t - rules.tmOpt) + structPen(hi.tm) + structPen(sd.tm) * 0.5 + structPen(sd.tm3);
    opts.push({ seq: primer, display: primer.slice(0, mmAt) + primer[mmAt].toLowerCase() + primer.slice(mmAt + 1), len: L, tm: t, gc: gc(primer), hp, sd, pen, termCls, extraCls,
      start: dir > 0 ? v0 - L + 1 : v0, end: dir > 0 ? v0 : v0 + L - 1, strand: dir, allele });
  }
  opts.sort((a, b) => a.pen - b.pen);
  return opts.slice(0, 3);
}

function designTARMS(seq, o) {
  const { rules, cond, variant } = o;
  if (!variant || variant.ref.length !== 1 || !/^[ACGT]$/.test(variant.alt)) return { error: 'T-ARMS-PCR needs a single-base change (SNP). Mark it with the variant box, brackets like [A/G], or an rsID.' };
  const v0 = variant.pos - 1, A1 = variant.ref, A2 = variant.alt, mmPos = o.mmPos || 2;
  const Lin = o.innerLen || [Math.max(15, rules.lenMin - 3), Math.max(rules.lenMax + 5, 30)];
  const bandMin = o.bandMin || 100, ratio = o.ratio || 1.2, sizeMin = o.sizeMin, sizeMax = o.sizeMax;
  const tmR = [rules.tmMin, rules.tmMax + 5];
  const results = [];
  for (const [fa, ra] of [[A1, A2], [A2, A1]]) {
    const FI = innerPrimer(seq, v0, fa, ra, 1, mmPos, Lin, rules, cond);
    const RI = innerPrimer(seq, v0, ra, fa, -1, mmPos, Lin, rules, cond);
    if (!FI.length || !RI.length) continue;
    for (const relax of [false, true]) {
      const FO = candidates(seq, 1, rules, cond, { relax, from: Math.max(0, v0 - sizeMax), to: Math.max(0, v0 - bandMin + 1), limit: 300, tmRange: tmR });
      const RO = candidates(seq, -1, rules, cond, { relax, from: v0 + bandMin - 30, to: Math.min(seq.length, v0 + sizeMax + 1), limit: 300, tmRange: tmR });
      const sets = [];
      for (const fi of FI) for (const ri of RI) for (const fo of FO) {
        if (fo.end >= fi.start) continue;
        const bandR = ri.end - fo.start + 1; // outer forward + inner reverse -> allele ra
        if (bandR < bandMin) continue;
        for (const ro of RO) {
          if (ro.start <= ri.end) continue;
          const outer = ro.end - fo.start + 1; if (outer < sizeMin || outer > sizeMax) continue;
          const bandF = ro.end - fi.start + 1; if (bandF < bandMin) continue; // inner forward + outer reverse -> allele fa
          const big = Math.max(bandF, bandR), small = Math.min(bandF, bandR);
          if (big / small < ratio || big - small < 30) continue;
          if (outer - big < 50) continue;
          const tms = [fo.tm, ro.tm, fi.tm, ri.tm], spread = Math.max(...tms) - Math.min(...tms);
          if (!relax && spread > 5) continue;
          const pen = fo.pen + ro.pen + fi.pen + ri.pen + spread * 1.2 + Math.abs(big / small - 1.6);
          sets.push({ fo, ro, fi, ri, outer, bandF, bandR, alleleF: fa, alleleR: ra, spread, pen, relaxed: relax });
        }
      }
      sets.sort((a, b) => a.pen - b.pen);
      let got = 0;
      for (const s of sets) {
        if (got >= 3) break;
        const ps = [s.fo, s.ro, s.fi, s.ri]; let worst = 0, worst3 = 0, wTm = 0, wTm3 = 0;
        for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) {
          const d = dimer(ps[i].seq, ps[j].seq, cond);
          if (d.tm > wTm) { wTm = d.tm; worst = d.dg; } if (d.tm3 > wTm3) { wTm3 = d.tm3; worst3 = d.dg3; }
        }
        if (!relax && (wTm > STRUCT_TM_MAX || wTm3 > STRUCT_TM_MAX)) continue;
        s.worstDimer = worst; s.worstDimer3 = worst3; s.worstDimerTm = wTm; s.worstDimer3Tm = wTm3;
        s.pen += structPen(wTm) * 0.5 + structPen(wTm3);
        if (results.some(r => (r.fo.start === s.fo.start && r.ro.start === s.ro.start && r.alleleF === s.alleleF) || (r.bandF === s.bandF && r.bandR === s.bandR))) continue;
        results.push(s); got++;
      }
      if (got) break;
    }
  }
  results.sort((a, b) => (a.relaxed - b.relaxed) || (a.pen - b.pen));
  return { sets: results.slice(0, 4) };
}

/* In silico PCR on the pasted template: every binding site of every primer on
   both strands (up to maxMM mismatches, last `protect` bases at the 3' end exact),
   then every product a rightward site and a leftward site can make. */
function primerSites(p, tpl, maxMM, protect) {
  const L = p.length, out = [], prc = rc(p);
  for (let i = 0; i + L <= tpl.length; i++) {
    // rightward: tpl[i..] equals p, 3' end at the right
    let ok = true;
    for (let k = L - protect; k < L; k++) if (tpl[i + k] !== p[k]) { ok = false; break; }
    if (ok) { let mm = 0; for (let k = 0; k < L - protect && mm <= maxMM; k++) if (tpl[i + k] !== p[k]) mm++; if (mm <= maxMM) out.push({ dir: 1, start: i, end: i + L - 1, mm }); }
    // leftward: tpl[i..] equals rc(p), the primer's 3' end sits at the left
    ok = true;
    for (let k = 0; k < protect; k++) if (tpl[i + k] !== prc[k]) { ok = false; break; }
    if (ok) { let mm = 0; for (let k = protect; k < L && mm <= maxMM; k++) if (tpl[i + k] !== prc[k]) mm++; if (mm <= maxMM) out.push({ dir: -1, start: i, end: i + L - 1, mm }); }
  }
  return out;
}
function inSilicoPCR(primers, tpl, opt = {}) {
  const maxMM = opt.maxMM == null ? 2 : opt.maxMM, protect = opt.protect || 5, maxSize = opt.maxSize || 4000;
  const sites = [];
  primers.forEach((p, idx) => { if (p.seq && p.seq.length >= 10) for (const s of primerSites(p.seq.toUpperCase(), tpl, maxMM, Math.min(protect, p.seq.length))) sites.push(Object.assign(s, { name: p.name, idx })); });
  const R = sites.filter(s => s.dir > 0), Lw = sites.filter(s => s.dir < 0), prods = [];
  for (const a of R) for (const b of Lw) {
    if (b.end <= a.end || b.start < a.start) continue;
    const size = b.end - a.start + 1; if (size > maxSize) continue;
    prods.push({ size, start: a.start, end: b.end, fwd: a.name, rev: b.name, fi: a.idx, ri: b.idx, mm: a.mm + b.mm });
  }
  prods.sort((x, y) => x.size - y.size);
  return { sites, products: prods };
}

function design(seq, o) {
  const mode = o.mode;
  if (mode === 'tarms') return designTARMS(seq, o);
  let res = designPairs(seq, o), relaxed = false;
  if (!res.length) { res = designPairs(seq, Object.assign({}, o, { relax: true })); relaxed = true; }
  return { pairs: res, relaxed };
}

const api = { rc, tm, gc, hairpin, hairpinInfo, dimer, STRUCT_TM_MAX, endStability, analyze, pairChecks, offTargets, parseInput, parseMutation, parseDbSnp,
  design, designPairs, designTARMS, candidates, inSilicoPCR, mmClass, productTm, naEq, DEF_COND, DEF_RULES, spansJunction };
if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.PD = api;
})(typeof window !== 'undefined' ? window : globalThis);
