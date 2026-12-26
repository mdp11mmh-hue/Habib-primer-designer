/* Primer design engine: thermodynamics, checks, input parsing and design for
   conventional PCR, qPCR (SYBR / TaqMan), RT-PCR exon-junction and T-ARMS-PCR.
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

// Duplex energy of a with b (both 5'->3'), antiparallel, ungapped diagonals
// with 1-2 nt internal mismatches. Returns {dg, dg3} kcal/mol (dg3: structure
// that pairs the 3'-terminal base of a, i.e. extendable).
function duplexA(a, b, st) {
  const la = a.length, lb = b.length, br = b.split('').reverse().join('');
  let best = 0, best3 = 0;
  for (let k = -(lb - 1); k < la; k++) {
    const cur = [];
    for (let i = Math.max(0, k); i < la && i - k < lb; i++) {
      const j = i - k, n = cur.length;
      if (comp(a[i]) !== br[j] || a[i] === 'N') { cur.push(null); continue; }
      const prevExists = i - 1 >= Math.max(0, k) && j - 1 >= 0;
      let e = 1.96 + (prevExists ? -0.8 : -0.2); // initiation + terminal mismatch / dangling end
      if (n >= 1 && cur[n - 1] !== null) e = Math.min(e, cur[n - 1] + stackDG(a[i - 1], a[i], st));
      if (n >= 2 && cur[n - 2] !== null && cur[n - 1] === null) e = Math.min(e, cur[n - 2] + 1.0);
      if (n >= 3 && cur[n - 3] !== null && cur[n - 1] === null && cur[n - 2] === null) e = Math.min(e, cur[n - 3] + 1.6);
      cur.push(e);
      const nextExists = i + 1 < la && j + 1 < lb, ee = e + (nextExists ? -0.8 : -0.2);
      if (ee < best) best = ee;
      if (i === la - 1 && ee < best3) best3 = ee;
    }
  }
  return { dg: best, dg3: best3 };
}
function dimer(a, b, c = DEF_COND) {
  const st = saltTermFor(c), x = duplexA(a, b, st), y = duplexA(b, a, st);
  return { dg: Math.min(x.dg, y.dg), dg3: Math.min(x.dg3, y.dg3) };
}
const LOOP = [[3, 3.5], [4, 3.5], [5, 3.3], [6, 4.0], [7, 4.2], [8, 4.3], [9, 4.5], [10, 4.6], [12, 5.0], [14, 5.1], [16, 5.3], [18, 5.5], [20, 5.7], [25, 6.1], [30, 6.3]];
function loopDG(n) {
  if (n > 30) return 6.3 + 2.44 * 0.0019872 * T37 * Math.log(n / 30);
  for (let i = 0; i < LOOP.length; i++) {
    if (LOOP[i][0] === n) return LOOP[i][1];
    if (LOOP[i][0] > n) { const [x0, y0] = LOOP[i - 1], [x1, y1] = LOOP[i]; return y0 + (y1 - y0) * (n - x0) / (x1 - x0); }
  }
  return 6.3;
}
function hairpin(s, c = DEF_COND) {
  const st = saltTermFor(c), n = s.length;
  let best = 0;
  for (let d = 4; d <= 2 * n - 6; d++) {
    const cur = [];
    for (let i = Math.max(0, d - (n - 1)); ; i++) {
      const j = d - i; if (j - i - 1 < 3) break;
      const m = cur.length;
      if (comp(s[i]) !== s[j]) { cur.push(null); continue; }
      let e = 0;
      if (m >= 1 && cur[m - 1] !== null) e = Math.min(e, cur[m - 1] + stackDG(s[i - 1], s[i], st));
      if (m >= 2 && cur[m - 2] !== null && cur[m - 1] === null) e = Math.min(e, cur[m - 2] + 1.0);
      cur.push(e);
      const tot = e + loopDG(j - i - 1);
      if (tot < best) best = tot;
    }
  }
  return best;
}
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
  const r = { seq, len: seq.length, tm: tm(seq, c), gc: gc(seq), hairpin: hairpin(seq, c) };
  const sd = dimer(seq, seq, c); r.selfDimer = sd.dg; r.selfDimer3 = sd.dg3;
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
  add('hairpin', 'Hairpin', r.hairpin >= -2 ? 'pass' : r.hairpin >= -3 ? 'warn' : 'fail', f1(r.hairpin) + ' kcal/mol',
    'A hairpin forms when the primer folds back on itself. Stable hairpins (ΔG below about −3 kcal/mol) stop it binding the template.');
  add('self', 'Self-dimer', r.selfDimer >= -6 ? 'pass' : r.selfDimer >= -9 ? 'warn' : 'fail', f1(r.selfDimer) + ' kcal/mol',
    'Two copies of the same primer can pair with each other. ΔG weaker than about −6 kcal/mol is safe; below −9 kcal/mol they compete with the template.');
  add('self3', 'Self-dimer at 3′ end', r.selfDimer3 >= -5 ? 'pass' : r.selfDimer3 >= -7 ? 'warn' : 'fail', f1(r.selfDimer3) + ' kcal/mol',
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
  out.push({ id: 'cross', label: 'Primer-dimer (F × R)', status: cd.dg >= -6 ? 'pass' : cd.dg >= -9 ? 'warn' : 'fail', value: f1(cd.dg) + ' kcal/mol',
    why: 'The forward and reverse primer must not pair with each other.' });
  out.push({ id: 'cross3', label: 'Primer-dimer at 3′ ends', status: cd.dg3 >= -5 ? 'pass' : cd.dg3 >= -7 ? 'warn' : 'fail', value: f1(cd.dg3) + ' kcal/mol',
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
    const hp = hairpin(k.seq, c), sd = dimer(k.seq, k.seq, c);
    if (!relax && (hp < -3 || sd.dg < -9 || sd.dg3 < -7)) continue;
    k.hp = hp; k.sd = sd;
    k.pen += Math.max(0, -2 - hp) + Math.max(0, -5 - sd.dg) * 0.5 + Math.max(0, -4 - sd.dg3);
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
    if (!relax && (cd.dg < -9 || cd.dg3 < -7)) continue;
    p.pen += Math.max(0, -6 - cd.dg) * 0.5 + Math.max(0, -5 - cd.dg3);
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
      const hp = hairpin(s, cond); if (hp < -3) continue;
      let pen = Math.abs(t - (meanTm + 8.5)) + (i - lo) * 0.05 + Math.abs(L - 24) * 0.1 + Math.max(0, -2 - hp);
      const gaps = [i - p.f.end - 1];
      let jn = null;
      if (o.junctions && o.junctions.length && o.rt) {
        const pr = { start: i, end: i + L - 1, strand: 1 };
        jn = o.junctions.find(J => J >= i + 4 && J <= i + L - 5);
        if (jn != null) pen -= 2;
        void pr;
      }
      const cd1 = dimer(s, p.f.seq, cond), cd2 = dimer(s, p.r.seq, cond);
      if (cd1.dg < -9 || cd2.dg < -9) continue;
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
    const t = tm(matchSeq, cond), hp = hairpin(primer, cond), sd = dimer(primer, primer, cond);
    const pen = Math.abs(t - rules.tmOpt) + Math.max(0, -2 - hp) + Math.max(0, -6 - sd.dg) * 0.5 + Math.max(0, -5 - sd.dg3);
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
        const ps = [s.fo, s.ro, s.fi, s.ri]; let worst = 0, worst3 = 0;
        for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) { const d = dimer(ps[i].seq, ps[j].seq, cond); worst = Math.min(worst, d.dg); worst3 = Math.min(worst3, d.dg3); }
        if (!relax && (worst < -9 || worst3 < -7)) continue;
        s.worstDimer = worst; s.worstDimer3 = worst3; s.pen += Math.max(0, -6 - worst) * 0.5 + Math.max(0, -5 - worst3);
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

const api = { rc, tm, gc, hairpin, dimer, endStability, analyze, pairChecks, offTargets, parseInput, parseMutation, parseDbSnp,
  design, designPairs, designTARMS, candidates, inSilicoPCR, mmClass, productTm, naEq, DEF_COND, DEF_RULES, spansJunction };
if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.PD = api;
})(typeof window !== 'undefined' ? window : globalThis);
