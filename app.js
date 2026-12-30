{
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f1 = x => (Math.round(x * 10) / 10).toFixed(1);
const fmt = n => n.toLocaleString('en-US');
const EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi';
const MAXLEN = 50000;

const S = { parsed: null, snp: null, variant: null, result: null, sel: 0, mode: 'pcr', tab: 'design', check: null };
// Privacy: nothing is saved in the browser or sent to a server; settings live only while the page is open.
const MEM = {};
const store = { get(k, d) { return k in MEM ? MEM[k] : d; }, set(k, v) { MEM[k] = v; } };
try { Object.keys(localStorage).filter(k => k.startsWith('pd.')).forEach(k => localStorage.removeItem(k)); } catch (e) {}

/* ---------- rules ---------- */
const RULE_IDS = ['lenMin', 'lenMax', 'tmMin', 'tmMax', 'tmOpt', 'tmDiff', 'gcMin', 'gcMax'];
const COND_IDS = ['na', 'mg', 'dntp', 'oligo'];
const SIZES = { pcr: [150, 800], sybr: [70, 200], taqman: [70, 150], rt: [80, 250], tarms: [250, 700] };
const SIZEOPT = { sybr: 110, taqman: 100, rt: 130 };
function setDefaults() {
  const r = PD.DEF_RULES, c = PD.DEF_COND;
  RULE_IDS.forEach(k => $(k).value = r[k]); COND_IDS.forEach(k => $(k).value = c[k]);
  $('clamp').checked = true; setSizes(S.mode); $('incFrom').value = ''; $('incTo').value = '';
}
function setSizes(m) { $('sizeMin').value = SIZES[m][0]; $('sizeMax').value = SIZES[m][1]; }
function num(id, d) { const v = parseFloat($(id).value); return isFinite(v) ? v : d; }
function readRules() {
  const r = {}; RULE_IDS.forEach(k => r[k] = num(k, PD.DEF_RULES[k]));
  r.clamp = $('clamp').checked; r.lenOpt = Math.min(Math.max(20, r.lenMin), r.lenMax);
  if (r.lenMin > r.lenMax) [r.lenMin, r.lenMax] = [r.lenMax, r.lenMin];
  if (r.tmMin > r.tmMax) [r.tmMin, r.tmMax] = [r.tmMax, r.tmMin];
  return r;
}
function readCond() { const c = {}; COND_IDS.forEach(k => c[k] = num(k, PD.DEF_COND[k])); return c; }
function ruleSummary() {
  const r = readRules();
  $('rulesum').textContent = `· ${r.lenMin}–${r.lenMax} nt · Tm ${r.tmMin}–${r.tmMax} °C · GC ${r.gcMin}–${r.gcMax}% · gap ≤ ${r.tmDiff} °C${r.clamp ? ' · GC clamp' : ''}`;
}
function saveForm() {
  const o = {}; [...RULE_IDS, ...COND_IDS, 'sizeMin', 'sizeMax'].forEach(k => o[k] = $(k).value);
  o.clamp = $('clamp').checked; o.mode = S.mode; store.set('form', o);
}
function loadForm() {
  const o = store.get('form', null); if (!o) return false;
  [...RULE_IDS, ...COND_IDS, 'sizeMin', 'sizeMax'].forEach(k => { if (o[k] != null) $(k).value = o[k]; });
  $('clamp').checked = o.clamp !== false; return true;
}

/* ---------- examples (made up for practice) ---------- */
function rng(seed) { let s = seed; return () => (s = (s * 16807) % 2147483647) / 2147483647; }
function fakeSeq(n, seed) { const r = rng(seed); let s = ''; for (let i = 0; i < n; i++) s += 'ACGT'[Math.floor(r() * 4)]; return s; }
function wrap60(s) { return s.match(/.{1,60}/g).join('\n'); }
function example1() {
  // Real sequence: hg38 chr3:12,351,226-12,352,026 from the UCSC Genome Browser, PPARG Pro12Ala (rs1801282, C/G) at the centre
  const s = 'TCTGCTCTGATAATTCTAAATACAGTACAGTTCACGCCCCTCACAAGACACTGAACATGTGGGTCACCGGCGAGACAGTGTGGCAATATTTTCCCTGTAATGTACCAAGTCTTGCCAAAGCAGTGAACATTATGACACAACTTTTTGTCACAGCTGGCTCCTAATAGGACAGTGCCAGCCAATTCAAGCCCAGTCCTTTCTGTGTTTATTCCCATCTCTCCCAAATATTTGGAAACTGATGTCTTGACTCATGGGTGTATTCACAAATTCTGTTACTTCAAGTCTTTTTCTTTTAACGGATTGATCTTTTGCTAGATAGAGACAAAATATCAGTGTGAATTACAGCAAACCCCTATTCCATGCTGTTATGGGTGAAACTCTGGGAGATTCTCCTATTGACCCAGAAAGCGATTCCTTCACTGATACACTGTCTGCAAACATATCACAAGGTAAAGTTCCTTCCAGATACGGCTATTGGGGACGTGGGGGCATTTATGTAAGGGTAAAATTGCTCTTGTAGTTTGTCTTCCAGGTTGTGTTTGTTTTAATACTATCATGTGTACACTCCAGTATTTTAATGCTTAGCTCGTTGCTATCGCGTTCATTTAAAAACATGTTCAGAACCTTAAAAAAGGAAACCTAACCTAATCTATTTTATCTCTGTGCATGGCTCCCATTTCCTGAATTTTAAGCATTAAAGGTATAGTTATATCCAAAAACAATCCTGTTCATTTTTATTTCCTGAGTTTGCATAGATTTCCCAAGAATACATAAGGGCTTTTTAGACTTGAAGGGTCACTT';
  return '>hg38 chr3:12351226-12352026 PPARG rs1801282 (Pro12Ala, C/G)\n' + wrap60(s.slice(0, 380)) + '\n' + s.slice(380, 400) + '[C/G]' + s.slice(401, 420) + '\n' + wrap60(s.slice(420));
}
function example3() {
  // Real sequence: hg38 chr2:226,795,428-226,796,228 from the UCSC Genome Browser, IRS1 Gly972Arg (rs1801278) at the centre.
  // IRS1 is on the minus strand, so the coding G>A change reads C>T on this plus-strand sequence.
  const s = 'AAAGTCTCGGAGCTATGCCTCCGCCGGCACCCTTGTGGGTCTGCACGGATCACTTTGGCACTCTGGTTGCGGTTAGGACTGAGGTTCACCCGGGTGAAGGCGCTCATGCCCCCAGGTCCTTGTGGGCCCCCCAGCAGGGACGAGTGGGCAGCCAGCTCTGCTGCCCCTTGAGGCCCAGTCGGGGAAGCAGAGGCTGCTGAGGATGAGGAGGCAGCAGCCATGGTGGCCCTGGGCAGGCTCACCTCCTCTGCAGCAATGCCTGTTCGCATGTCAGCATAGCTTACAGGGGCAGCTGGCGAGGTGTCCACGTAGCTCTGACGGGGACAACTCATCTGCATGGTCATGTAGTCACCCCGGCTGCTGGGCACTGCCCGGGTAGGCCTGCAAATGCTAGCAGCCCCGGGAGGTGCAGGGCCCAGTCTGCCCATCTCGACCCCAGTGCTCTCCTGCCAGGCTGCCCTCCGGCCCGGCCCCAGGTCCATCTTCATGTACTCCTCAGTGCCAGTCTCTTCCTCTCTGGGAGCTGGCTGGAGCTGGGATGGACACCTGACAGAAGGTGAGCTGTGGAAAGCCACCGGGCCAGACAAGTAGCCAGACTGATCACTCCCAAATTCAATATTGACATATTCCCCCGGGCTCTTGGGCTCTGGAGGGTGCAGCAAGGGCTGCTGCTGCTGCTGCTGCTCTCGGGCCCGAGGTAAGGTGCTGGCCTTGGGATCCCCCAGGGACAGCCTCGTGGGCCGGGCCAGGCGGCTATTGGTCTGAGCAGCTGTGTCCACCTTTCGAGGCAGATGGGGCTGC';
  return '>hg38 chr2:226795428-226796228 IRS1 rs1801278 (Gly972Arg, plus strand C/T)\n' + wrap60(s.slice(0, 380)) + '\n' + s.slice(380, 400) + '[C/T]' + s.slice(401, 420) + '\n' + wrap60(s.slice(420));
}
function example2() {
  const s = fakeSeq(900, 11);
  return { text: '>Example mRNA, made up for practice\n' + wrap60(s), juncs: '168, 341, 502, 690' };
}

/* ---------- step 1: sequence ---------- */
function setSrc(k) {
  ['paste', 'acc', 'rs'].forEach(x => { $('src-' + x).setAttribute('aria-pressed', x === k); $('h-' + x).classList.toggle('hide', x !== k); });
}
function accLink() {
  const a = $('acc').value.trim().replace(/\s/g, '');
  if (!/^[A-Za-z]{1,6}_?\d+(\.\d+)?$/.test(a)) { $('accLink').classList.add('hide'); return; }
  const from = parseInt($('accFrom').value), to = parseInt($('accTo').value);
  let u = `${EUTILS}?db=nuccore&id=${encodeURIComponent(a)}&rettype=gb&retmode=text`;
  if (from > 0 && to > from) u += `&seq_start=${from}&seq_stop=${to}`;
  $('accLink').href = u; $('accLink').classList.remove('hide');
}
function rsLink() {
  const m = $('rsid').value.trim().match(/^rs?(\d+)$/i);
  if (!m) { $('rsLink').classList.add('hide'); return; }
  $('rsLink').href = `https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/${m[1]}`; $('rsLink').classList.remove('hide');
}
function flankLink() {
  const s = S.snp; if (!s) return;
  const F = +$('flank').value, a = Math.max(1, s.pos - F), b = s.pos + F + s.ref.length - 1;
  $('flankLink').href = `${EUTILS}?db=nuccore&id=${encodeURIComponent(s.acc)}&rettype=fasta&retmode=text&seq_start=${a}&seq_stop=${b}`;
  S.snpRange = { start: a, end: b };
}
function onSeq() {
  const p = PD.parseInput($('seq').value);
  const info = $('seqinfo');
  if (p.kind === 'dbsnp') {
    if (!p.snp) { info.innerHTML = '<span class="err">The dbSNP text could not be read.</span>'; return; }
    S.snp = p.snp; setSrc('rs'); $('rsid').value = p.snp.id; rsLink();
    $('rsStep2').classList.remove('hide');
    $('rsInfo').innerHTML = `<b>${esc(p.snp.id)}</b>${p.snp.gene ? ' in ' + esc(p.snp.gene) : ''}: ${esc(p.snp.ref)} &gt; ${esc(p.snp.alts.join(', '))} on ${esc(p.snp.acc)} at ${fmt(p.snp.pos)}${p.snp.asm ? ' (' + esc(p.snp.asm) + ')' : ''}. Now open the flanking sequence, copy all and paste it in the box, replacing this text.`;
    flankLink();
    info.innerHTML = 'SNP data read. Next, paste the flanking sequence.';
    S.parsed = null; refreshVariant(); return;
  }
  S.parsed = p;
  if (p.kind === 'empty') { info.textContent = 'No sequence yet.'; refreshVariant(); return; }
  if (p.kind === 'error') { info.innerHTML = `<span class="err">${esc(p.notes[0])}</span>`; return; }
  const bits = [`<b>${fmt(p.seq.length)} bp</b>`];
  if (p.kind === 'genbank') bits.push('GenBank');
  if (p.kind === 'fasta') bits.push('FASTA');
  if (p.name) bits.push(esc(p.name.slice(0, 80)));
  if (p.exons.length) bits.push(`${p.exons.length} exons`);
  if (p.cdsStart) bits.push(`CDS starts at ${p.cdsStart}`);
  // dbSNP flank: place the SNP automatically
  if (S.snp && !p.variant) {
    const s = S.snp, r = p.range;
    let idx = null;
    if (r && r.acc.split('.')[0] === s.acc.split('.')[0] && s.pos >= r.start && s.pos <= r.end) idx = s.pos - r.start + 1;
    else if (!r && S.snpRange && p.seq.length === S.snpRange.end - S.snpRange.start + 1) idx = s.pos - S.snpRange.start + 1;
    if (idx) {
      p.variant = { pos: idx, ref: s.ref, alt: s.alts[0] || 'N', alts: s.alts, label: s.id, from: 'rsid' };
      const here = p.seq.substr(idx - 1, s.ref.length);
      if (here !== s.ref) p.variant.warn = `The flank has ${here} at the SNP, not ${s.ref}. The SNP data and the flank may come from different versions.`;
    }
  }
  if (S.snp && !p.variant) bits.push(`<span class="err">${esc(S.snp.id)} could not be placed in this sequence. Paste the flanking sequence from the link in the rsID tab, or mark the SNP with brackets like [${esc(S.snp.ref)}/${esc(S.snp.alts[0] || 'N')}].</span>`);
  if (p.seq.length > MAXLEN) bits.push(`<span class="err">longer than ${fmt(MAXLEN)} bp: paste a smaller region</span>`);
  info.innerHTML = bits.join(' · ') + p.notes.map(n => `<br><span class="small">${esc(n)}</span>`).join('');
  if (p.exons.length > 1) $('juncs').value = p.exons.slice(0, -1).map(e => e.end).join(', ');
  if (p.cdsStart && !$('cds').dataset.touched) $('cds').value = p.cdsStart;
  refreshVariant();
}


/* ---------- automatic lookups (work when the page is hosted on an ordinary website) ---------- */
const UCSC_API = 'https://api.genome.ucsc.edu';
async function getText(url, ms = 20000) {
  const c = new AbortController(), t = setTimeout(() => c.abort(), ms);
  try { const r = await fetch(url, { signal: c.signal }); if (!r.ok) throw new Error('HTTP ' + r.status); return await r.text(); }
  finally { clearTimeout(t); }
}
const getJSON = async url => JSON.parse(await getText(url));
async function rsViaUCSC(rs, F, genome) {
  const s = await getJSON(`${UCSC_API}/search?search=${rs}&genome=${genome}`);
  let win = null;
  for (const pm of s.positionMatches || []) for (const m of pm.matches || [])
    if (!win && (m.posName || '').toLowerCase() === rs && /^chr[\w]+:\d+-\d+$/.test(m.position || '')) win = m.position;
  if (!win) throw new Error(`${rs} was not found in ${genome}`);
  const [, chrom, a, b] = win.match(/^(chr\w+):(\d+)-(\d+)$/);
  const t = await getJSON(`${UCSC_API}/getData/track?genome=${genome};track=dbSnp155;chrom=${chrom};start=${+a - 1};end=${+b}`);
  const rec = (t.dbSnp155 || []).find(r => r.name === rs);
  if (!rec) throw new Error(`${rs} has no dbSNP record in ${genome}`);
  const ref = rec.ref.toUpperCase(); let alts = rec.alts.split(',').map(z => z.trim().toUpperCase()).filter(Boolean);
  // put the allele that dbSNP's frequency sources most often call the minor (or major non-reference) allele first
  const tally = {};
  for (const f of ['minorAllele', 'majorAllele']) for (const a of String(rec[f] || '').split(',')) { const b = a.trim().toUpperCase(); if (b && b !== ref && alts.includes(b)) tally[b] = (tally[b] || 0) + 1; }
  alts = alts.slice().sort((x, y) => (tally[y] || 0) - (tally[x] || 0));
  const st = Math.max(0, rec.chromStart - F), en = rec.chromEnd + F;
  const q = await getJSON(`${UCSC_API}/getData/sequence?genome=${genome};chrom=${chrom};start=${st};end=${en}`);
  const dna = (q.dna || '').toUpperCase(), off = rec.chromStart - st;
  if (dna.substr(off, ref.length) !== ref) throw new Error('the downloaded sequence does not match the SNP');
  return { label: `${genome} ${chrom}:${st + 1}-${en} ${rs}`, before: dna.slice(0, off), after: dna.slice(off + ref.length), ref, alts, cls: rec.class };
}
async function rsViaNCBI(rs, F) {
  const snp = PD.parseDbSnp(await getJSON(`https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/${rs.slice(2)}`));
  const a = Math.max(1, snp.pos - F), b = snp.pos + snp.ref.length - 1 + F;
  const fa = await getText(`${EUTILS}?db=nuccore&id=${encodeURIComponent(snp.acc)}&rettype=fasta&retmode=text&seq_start=${a}&seq_stop=${b}`);
  const dna = fa.split('\n').slice(1).join('').replace(/\s/g, '').toUpperCase(), off = snp.pos - a;
  if (dna.substr(off, snp.ref.length) !== snp.ref) throw new Error('the downloaded sequence does not match the SNP');
  return { label: `${snp.acc}:${a}-${b} ${rs}${snp.gene ? ' ' + snp.gene : ''}`, before: dna.slice(0, off), after: dna.slice(off + snp.ref.length), ref: snp.ref, alts: snp.alts, cls: snp.type };
}
async function autoRs() {
  const m = $('rsid').value.trim().match(/^rs?(\d+)$/i), box = $('autoMsg');
  if (!m) { box.innerHTML = '<span class="err">Type an rsID like rs1801282.</span>'; return; }
  const rs = 'rs' + m[1], F = +$('flank').value, genome = $('rsGenome').value;
  box.textContent = `Looking up ${rs}…`; $('rsAuto').disabled = true; setStatus('busy', `Loading ${rs}…`);
  let r = null, errs = [];
  try { r = await rsViaUCSC(rs, F, genome); } catch (e) { errs.push('UCSC: ' + e.message); }
  if (!r && genome === 'hg38') { try { r = await rsViaNCBI(rs, F); } catch (e) { errs.push('NCBI: ' + e.message); } }
  $('rsAuto').disabled = false;
  if (!r) {
    const blocked = errs.some(x => /Failed to fetch|NetworkError|Load failed|aborted|CSP|blocked/i.test(x));
    box.innerHTML = blocked
      ? '<span class="err">This copy of the page can’t connect to UCSC or NCBI (claude.ai blocks it). Use the steps below, or open the hosted copy of the tool.</span>'
      : `<span class="err">Couldn’t load ${esc(rs)}: ${esc(errs.join('; '))}.</span>`;
    rsLink(); setStatus('error', `Could not load ${rs}`); return;
  }
  setStatus('done', `Loaded ${rs} at ${clock()}. Choose a PCR type and press Design.`);
  S.snp = null; $('rsStep2').classList.add('hide');
  const fasta = `>${r.label} (${r.ref}/${r.alts.join('/')})\n` + wrap60(r.before) + `\n[${r.ref}/${r.alts.join('/')}]\n` + wrap60(r.after);
  $('seq').value = fasta; $('mut').value = ''; onSeq();
  box.innerHTML = `Loaded <b>${esc(rs)}</b>: ${esc(r.ref)} &gt; ${esc(r.alts.join(', '))}, ${fmt(r.before.length + r.after.length + r.ref.length)} bp around it.${r.cls && r.cls !== 'snv' ? ' <span class="err">This is not a single-base SNP, so T-ARMS-PCR won’t apply.</span>' : ''}`;
}
async function autoAcc() {
  const a = $('acc').value.trim().replace(/\s/g, ''), box = $('accMsg');
  if (!/^[A-Za-z]{1,6}_?\d+(\.\d+)?$/.test(a)) { box.innerHTML = '<span class="err">Type an accession like NM_000546.6.</span>'; return; }
  const from = parseInt($('accFrom').value), to = parseInt($('accTo').value);
  let u = `${EUTILS}?db=nuccore&id=${encodeURIComponent(a)}&rettype=gb&retmode=text`;
  if (from > 0 && to > from) u += `&seq_start=${from}&seq_stop=${to}`;
  box.textContent = `Loading ${a}…`; $('accAuto').disabled = true;
  try {
    const t = await getText(u, 30000);
    if (!/^LOCUS/m.test(t)) throw new Error('NCBI did not return a GenBank record');
    $('seq').value = t; onSeq(); box.textContent = `Loaded ${a}.`; setStatus('done', `Loaded ${a} at ${clock()}. Choose a PCR type and press Design.`);
  } catch (e) {
    box.innerHTML = /Failed to fetch|NetworkError|Load failed|aborted/i.test(e.message)
      ? '<span class="err">This copy of the page can’t connect to NCBI (claude.ai blocks it). Use the link and steps below.</span>'
      : `<span class="err">Couldn’t load ${esc(a)}: ${esc(e.message)}.</span>`;
    accLink();
  }
  $('accAuto').disabled = false;
}

/* ---------- step 2: variant ---------- */
function refreshVariant() {
  const p = S.parsed, box = $('varinfo'); S.variant = null; $('altWrap').classList.add('hide');
  if (!p || !p.seq) { box.textContent = 'Load a sequence first.'; return; }
  let v = null;
  const typed = $('mut').value.trim();
  if (typed) {
    v = PD.parseMutation(typed, p.seq, parseInt($('cds').value) || p.cdsStart);
    if (v && v.error) { box.innerHTML = `<span class="err">${esc(v.error)}</span>`; return; }
  } else if (p.variant) v = Object.assign({}, p.variant);
  if (!v) { box.textContent = 'No variant marked. Primers can go anywhere.'; return; }
  if (v.alts && v.alts.length > 1) {
    const sel = $('altSel'), cur = sel.value;
    sel.innerHTML = v.alts.map(a => `<option>${esc(a)}</option>`).join('');
    if (v.alts.includes(cur)) sel.value = cur;
    v.alt = sel.value; $('altWrap').classList.remove('hide');
  }
  S.variant = v;
  const i = v.pos - 1, s = p.seq;
  box.innerHTML = `<b>${esc(v.label)}</b> at position ${fmt(v.pos)}: <span class="sq">${esc(s.slice(Math.max(0, i - 10), i))}<span class="mm">[${esc(v.ref)}&gt;${esc(v.alt)}]</span>${esc(s.slice(i + v.ref.length, i + v.ref.length + 10))}</span>` +
    (v.warn ? `<br><span class="err">${esc(v.warn)}</span>` : '');
}

/* ---------- step 3: mode ---------- */
function setMode(m, keepSizes) {
  S.mode = m; $('o-rt').classList.toggle('hide', m !== 'rt'); $('o-tarms').classList.toggle('hide', m !== 'tarms');
  if (!keepSizes) setSizes(m);
  $('go').textContent = m === 'tarms' ? 'Design T-ARMS primers' : m === 'taqman' ? 'Design primers and probe' : 'Design primers';
}

/* ---------- design ---------- */
function run(quiet) {
  $('msg').textContent = '';
  const p = S.parsed;
  if (!p || !p.seq) { $('msg').textContent = 'Paste or load a sequence in step 1 first.'; return; }
  if (p.seq.length > MAXLEN) { $('msg').textContent = `The sequence is ${fmt(p.seq.length)} bp. Paste a region under ${fmt(MAXLEN)} bp.`; return; }
  if (p.seq.length < 60) { $('msg').textContent = 'The sequence is too short to design primers.'; return; }
  const rules = readRules(), cond = readCond(), mode = S.mode;
  const o = { mode, rules, cond, sizeMin: num('sizeMin', 100), sizeMax: num('sizeMax', 1000), variant: S.variant, sizeOpt: SIZEOPT[mode], n: 5 };
  if (o.sizeMin > o.sizeMax) [o.sizeMin, o.sizeMax] = [o.sizeMax, o.sizeMin];
  const a = parseInt($('incFrom').value), b = parseInt($('incTo').value);
  if (a > 0) { o.include = [a - 1, (b >= a ? b : a) - 1]; o.margin = 0; }
  if (mode === 'pcr' && S.variant && !o.include) { o.include = [S.variant.pos - 1, S.variant.pos - 1 + S.variant.ref.length - 1]; o.margin = 50; }
  if (mode === 'taqman') o.probe = true;
  if (mode === 'rt') {
    const js = $('juncs').value.split(/[^0-9]+/).map(x => parseInt(x)).filter(x => x > 0 && x < p.seq.length).map(x => x - 1);
    if (!js.length) { $('msg').textContent = 'RT-PCR needs exon ends. Paste a GenBank record, which lists exons, or type them in step 3.'; return; }
    o.rt = $('rtmode').value; o.junctions = js;
  }
  if (mode === 'tarms') {
    if (!S.variant) { $('msg').textContent = 'T-ARMS-PCR needs a SNP. Mark it with [A/G] brackets, the change box in step 2, or an rsID.'; return; }
    o.mmPos = +$('mmpos').value; o.bandMin = num('bandmin', 100);
  }
  $('go').disabled = true; $('go').textContent = 'Designing…'; setStatus('busy', 'Designing primers…');
  saveForm();
  setTimeout(() => {
    let res;
    try { res = PD.design(p.seq, o); } catch (e) { res = { error: 'Something went wrong while designing: ' + e.message }; }
    S.result = { res, o, seq: p.seq, variant: S.variant }; S.sel = 0;
    setMode(mode, true); $('go').disabled = false;
    render();
    if (res.error) setStatus('error', 'Stopped: ' + res.error);
    else if ((res.pairs && !res.pairs.length) || (res.sets && !res.sets.length)) setStatus('error', 'Finished, but no primers fitted. See the notes below.');
    else setStatus('done', `Finished at ${clock()}: ${res.sets ? res.sets.length + ' T-ARMS set' + (res.sets.length > 1 ? 's' : '') : res.pairs.length + ' primer pair' + (res.pairs.length > 1 ? 's' : '')} ready`);
    if (!quiet && window.innerWidth < 1040) $('out').scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth' });
  }, 30);
}


/* ---------- in silico PCR ---------- */
const GENOMES = [['hg38', 'Human (hg38)', 'Homo sapiens'], ['hg19', 'Human (hg19)', 'Homo sapiens'], ['mm39', 'Mouse (mm39)', 'Mus musculus'], ['mm10', 'Mouse (mm10)', 'Mus musculus'], ['rn7', 'Rat (rn7)', 'Rattus norvegicus']];
S.isMM = store.get('isMM', 2); S.isProt = store.get('isProt', 5); S.isDb = store.get('isDb', 'hg38');
function ucscUrl(f, r) {
  return `https://genome.ucsc.edu/cgi-bin/hgPcr?db=${encodeURIComponent(S.isDb)}&wp_target=genome&wp_f=${f}&wp_r=${r}&wp_size=4000&wp_perfect=15&wp_good=15&Submit=submit`;
}
function pbUrl(f, r) {
  const g = GENOMES.find(x => x[0] === S.isDb) || GENOMES[0];
  return `https://www.ncbi.nlm.nih.gov/tools/primer-blast/index.cgi?PRIMER_LEFT_INPUT=${f}&PRIMER_RIGHT_INPUT=${r}&ORGANISM=${encodeURIComponent(g[2])}`;
}
function isControls(arms) {
  return `<div class="row">
    <div><label for="isMM">Mismatches allowed</label><select id="isMM">${[0, 1, 2, 3].map(n => `<option value="${n}"${n === S.isMM ? ' selected' : ''}>${n}</option>`).join('')}</select></div>
    ${arms ? '' : `<div><label for="isProt">3′ bases that must match</label><select id="isProt">${[3, 5, 8].map(n => `<option value="${n}"${n === S.isProt ? ' selected' : ''}>${n}</option>`).join('')}</select></div>`}
  </div>`;
}
function genomeLinks(f, r, note) {
  const demo = S.parsed && /made up for practice/i.test(S.parsed.name || '');
  return `<div class="genome"><label for="isDb">Check against a whole genome</label>
    ${demo ? '<div class="notice">You are using the made-up practice sequence, so a genome search will find no product. Paste a real gene sequence, accession or rsID first.</div>' : ''}
    <select id="isDb">${GENOMES.map(g => `<option value="${g[0]}"${g[0] === S.isDb ? ' selected' : ''}>${g[1]}</option>`).join('')}</select>
    <div class="tools" style="margin-top:8px"><a class="linkbtn" href="${ucscUrl(f, r)}" target="_blank" rel="noopener">Run UCSC In-Silico PCR</a>
    <a class="linkbtn pb" href="${pbUrl(f, r)}" target="_blank" rel="noopener" data-copy="${f}\n${r}">Open Primer-BLAST</a></div>
    <p class="small">UCSC runs the search as soon as it opens and lists every genomic product. Primer-BLAST also checks transcripts; the button copies both primers, so paste them in if its boxes are empty.${note ? ' ' + esc(note) : ''}</p></div>`;
}
function prodTable(prods, expect) {
  if (!prods.length) return '<p><b>No product</b> in this template.</p>';
  return `<div class="scroll"><table class="stack"><thead><tr><th>Product</th><th>Position</th><th>Primers</th><th>Mismatches</th><th>What it is</th></tr></thead><tbody>${prods.slice(0, 12).map(q => {
    const ok = expect(q);
    return `<tr><td><b>${q.size} bp</b></td><td>${fmt(q.start + 1)}–${fmt(q.end + 1)}</td><td>${esc(q.fwd)} + ${esc(q.rev)}</td><td>${q.mm}</td><td>${ok ? '<span class="badge pass">Expected</span>' : '<span class="badge warn">Extra product</span>'}</td></tr>`;
  }).join('')}</tbody></table></div>${prods.length > 12 ? `<p class="small">${prods.length - 12} more not shown.</p>` : ''}`;
}
function isPair(seq, f, r, expStart, expEnd) {
  const res = PD.inSilicoPCR([{ name: 'F', seq: f }, { name: 'R', seq: r }], seq, { maxMM: S.isMM, protect: S.isProt });
  const exp = q => q.fwd === 'F' && q.rev === 'R' && q.start === expStart && q.end === expEnd;
  const extra = res.products.filter(q => !exp(q)).length, hit = res.products.some(exp);
  return { res, exp, extra, hit };
}
function isPairHTML(x, seq, size) {
  const verdict = x.hit && !x.extra ? `<p>${badge('pass')} <b>One product of ${size} bp</b>, exactly as designed.</p>`
    : x.hit ? `<p>${badge('warn')} <b>The ${size} bp product plus ${x.extra} extra product${x.extra > 1 ? 's' : ''}</b> in this template.</p>`
    : `<p>${badge('fail')} <b>The designed product was not found</b> with these settings.</p>`;
  return `<div class="insilico"><h3>Confirm the product: in silico PCR</h3>
    <p class="why">The page runs a virtual PCR on your sequence: it finds every place each primer can bind on both strands, then every product two facing sites can make (up to 4 kb). Extra products mean the primers could also amplify something else, including F+F or R+R products.</p>
    ${isControls(false)}${verdict}${prodTable(x.res.products, x.exp)}</div>`;
}


/* ---------- status and QC icons ---------- */
const ICON = {
  done: '<svg viewBox="0 0 24 24" width="22" height="22" aria-hidden="true"><circle cx="12" cy="12" r="11" fill="currentColor"/><path d="M6.5 12.5l3.5 3.5 7.5-8" fill="none" stroke="#fff" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  busy: '<svg viewBox="0 0 24 24" width="22" height="22" aria-hidden="true" class="spin"><circle cx="12" cy="12" r="9" fill="none" stroke="currentColor" stroke-opacity=".25" stroke-width="3"/><path d="M12 3a9 9 0 0 1 9 9" fill="none" stroke="currentColor" stroke-width="3" stroke-linecap="round"/></svg>',
  error: '<svg viewBox="0 0 24 24" width="22" height="22" aria-hidden="true"><circle cx="12" cy="12" r="11" fill="currentColor"/><path d="M8 8l8 8M16 8l-8 8" stroke="#fff" stroke-width="2.6" stroke-linecap="round"/></svg>',
  qc: { pass: '<path d="M8 12.5l3 3 5-6" fill="none" stroke="#fff" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"/>',
        warn: '<path d="M12 7.5v5.5" stroke="#fff" stroke-width="2.4" stroke-linecap="round"/><circle cx="12" cy="16.3" r="1.4" fill="#fff"/>',
        fail: '<path d="M9 9l6 6M15 9l-6 6" stroke="#fff" stroke-width="2.4" stroke-linecap="round"/>' }
};
function qcIcon(st, size = 22) {
  return `<svg viewBox="0 0 24 24" width="${size}" height="${size}" aria-hidden="true"><path d="M12 1.8l8.5 3.2v6.3c0 5.4-3.6 9.6-8.5 11-4.9-1.4-8.5-5.6-8.5-11V5z" fill="currentColor"/>${ICON.qc[st]}</svg>`;
}
const QC_WORD = { pass: 'QC passed', warn: 'QC: check', fail: 'QC failed' };
function qcBadge(q, detail) {
  return `<span class="qc ${q.st}" title="${esc(detail || '')}">${qcIcon(q.st)}<span>${QC_WORD[q.st]}</span></span>`;
}
function qcOf(checks, extraFail, extraWarn) {
  const f = checks.filter(c => c.status === 'fail').length + (extraFail ? 1 : 0);
  const w = checks.filter(c => c.status === 'warn').length + (extraWarn ? 1 : 0);
  return { st: f ? 'fail' : w ? 'warn' : 'pass', f, w, n: checks.length + (extraFail != null ? 1 : 0) };
}
function setStatus(kind, text) {
  const el = $('runStatus'); if (!el) return;
  el.className = 'runstatus ' + kind;
  el.innerHTML = (kind === 'busy' ? ICON.busy : kind === 'error' ? ICON.error : ICON.done) + `<span>${esc(text)}</span>`;
  el.hidden = false;
}
function clock() { const d = new Date(); return d.toLocaleTimeString([], { hour: '2-digit', minute: '2-digit' }); }
function showEmpty() {
  $('out').innerHTML = `<div class="empty"><h2>Your results will appear here</h2>
    <p>Load a sequence in step 1, or tap one of the examples, then press <b>Design</b>.</p>
    <p class="small">Everything runs inside your own browser. Your sequences and results are not saved and are not sent to a server, so nobody else can see your work. Only an rsID or accession you choose to load is looked up at UCSC or NCBI.</p></div>`;
  const st = $('runStatus'); if (st) st.hidden = true;
}
function clearAll() {
  $('seq').value = ''; $('mut').value = ''; $('cds').value = ''; delete $('cds').dataset.touched;
  $('rsid').value = ''; $('acc').value = ''; $('accFrom').value = ''; $('accTo').value = '';
  ['autoMsg', 'accMsg', 'msg'].forEach(id => { const e = $(id); if (e) e.textContent = ''; });
  $('cF').value = ''; $('cR').value = ''; $('cP').value = '';
  S.snp = null; S.result = null; S.check = null; S.A = null; S.csv = S.txt = S.amp = '';
  for (const k in MEM) delete MEM[k];
  $('rsStep2').classList.add('hide');
  setDefaults(); $('m-pcr').checked = true; setMode('pcr'); ruleSummary(); onSeq(); showEmpty();
  try { navigator.clipboard && navigator.clipboard.writeText(''); } catch (e) {}
}

/* ---------- rendering helpers ---------- */
const badge = st => `<span class="badge ${st}">${st === 'pass' ? 'Pass' : st === 'warn' ? 'Check' : 'Fail'}</span>`;
function checkList(checks) {
  return '<ul class="checks">' + checks.map(c => `<li>${badge(c.status)} ${esc(c.label)}: <b>${esc(c.value)}</b><span class="why">${esc(c.why)}</span></li>`).join('') + '</ul>';
}
function seqHTML(s) { return esc(s).replace(/[acgt]/g, m => `<span class="mm" title="deliberate mismatch">${m}</span>`); }
function gelSVG(lanes, title) {
  // lanes: [{label, bands:[bp]}]; ladder first
  const W = 240, H = 300, top = 34, bot = 18, lo = Math.log10(50), hi = Math.log10(1600);
  const y = bp => top + (hi - Math.log10(bp)) / (hi - lo) * (H - top - bot);
  const ladder = [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1500];
  const all = [{ label: 'Ladder', bands: ladder, ladder: true }, ...lanes];
  const lw = (W - 30) / all.length;
  let g = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(title)}"><rect x="0" y="0" width="${W}" height="${H}" rx="8" fill="var(--gel)"/>`;
  all.forEach((l, i) => {
    const x = 26 + i * lw, w = lw - 8;
    g += `<rect x="${x}" y="${top - 12}" width="${w}" height="6" fill="#000" opacity=".6"/>`;
    g += `<text x="${x + w / 2}" y="16" fill="#cfd6e4" font-size="10" text-anchor="middle" font-family="Literata,serif">${esc(l.label)}</text>`;
    for (const b of l.bands) {
      if (b < 50 || b > 1600) continue;
      g += `<rect x="${x}" y="${y(b) - 2}" width="${w}" height="${l.ladder && b !== 500 ? 3 : 4}" rx="1.5" fill="${l.ladder ? '#9fb4d6' : '#ffe9a8'}" opacity="${l.ladder ? .75 : 1}"/>`;
    }
  });
  for (const b of [100, 300, 500, 1000, 1500]) g += `<text x="22" y="${y(b) + 3}" fill="#9fb4d6" font-size="9" text-anchor="end">${b}</text>`;
  return g + '</svg>';
}
function mapSVG(seq, items, juncs, variant) {
  // items: [{start,end,strand,kind:'f'|'r'|'p',label}] 0-based
  const n = seq.length, W = 700, H = 140, x0 = 10, x1 = W - 10, sx = i => x0 + (i / n) * (x1 - x0);
  let g = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Map of primer positions on the template">`;
  g += `<rect x="${x0}" y="80" width="${x1 - x0}" height="8" rx="4" fill="var(--line)"/>`;
  if (juncs && juncs.length) {
    const ends = [...juncs, n - 1]; let st = 0;
    ends.forEach((e, k) => { g += `<rect x="${sx(st)}" y="76" width="${Math.max(1, sx(e + 1) - sx(st) - 1.5)}" height="16" rx="3" fill="${k % 2 ? 'var(--soft)' : 'var(--ink)'}" opacity=".22"/>`; st = e + 1; });
    g += `<text x="${x0}" y="122" font-size="12" fill="var(--soft)">Shaded blocks are exons</text>`;
  }
  const step = Math.pow(10, Math.floor(Math.log10(n / 4))), ticks = [];
  for (let t = step; t < n; t += step) if (ticks.length < 12) ticks.push(t);
  for (const t of ticks) g += `<line x1="${sx(t)}" x2="${sx(t)}" y1="92" y2="97" stroke="var(--soft)"/><text x="${sx(t)}" y="108" font-size="11" fill="var(--soft)" text-anchor="middle">${fmt(t)}</text>`;
  if (variant) {
    const vx = sx(variant.pos - 1);
    g += `<line x1="${vx}" x2="${vx}" y1="14" y2="98" stroke="var(--red)" stroke-width="2"/><text x="${vx}" y="${H - 2}" font-size="12" fill="var(--red)" text-anchor="middle">${esc(variant.ref)}&gt;${esc(variant.alt)}</text>`;
  }
  const lanes = { f: 50, r: 66, p: 22 }, CW = 6.4, ROW = 13, boxes = [], drawn = [];
  const hits = (q) => boxes.some(o => q.x0 < o.x1 + 3 && o.x0 < q.x1 + 3 && q.y0 < o.y1 && o.y0 < q.y1);
  // arrows first, so labels can avoid them
  for (const it of items) {
    const a = sx(it.start), b = Math.max(sx(it.end + 1), a + 8), yy = it.y ?? lanes[it.kind] ?? 50, col = it.kind === 'f' ? 'var(--red)' : it.kind === 'r' ? 'var(--blue)' : 'var(--ink)';
    if (it.kind === 'p') { g += `<rect x="${a}" y="${yy - 4}" width="${b - a}" height="8" rx="2" fill="${col}"/>`; }
    else {
      const head = it.strand > 0 ? `${b},${yy} ${b - 6},${yy - 6} ${b - 6},${yy + 6}` : `${a},${yy} ${a + 6},${yy - 6} ${a + 6},${yy + 6}`;
      g += `<rect x="${it.strand > 0 ? a : a + 5}" y="${yy - 2.5}" width="${Math.max(2, b - a - 5)}" height="5" fill="${col}"/><polygon points="${head}" fill="${col}"/>`;
    }
    boxes.push({ x0: a, x1: b, y0: yy - 6, y1: yy + 6 });
    drawn.push({ it, a, b, yy, col });
  }
  // labels must not cross the variant line or each other: try centred, then flush with either end of the arrow,
  // then just beside it; move up a row only if every place collides
  if (variant) { const vx = sx(variant.pos - 1); boxes.push({ x0: vx - 1, x1: vx + 1, y0: 0, y1: 100 }); }
  let top = 14;
  for (const { it, a, b, yy, col } of drawn) {
    const w = CW * String(it.label).length, mid = (a + b) / 2;
    const opts = [['middle', mid - w / 2, mid], ['end', b - w, b], ['start', a, a], ['end', a - 4 - w, a - 4], ['start', b + 4, b + 4]];
    let pick = null;
    for (let row = 0; row < 6 && !pick; row++) {
      const y = yy - 8 - row * ROW;
      for (const [anc, lx, tx] of opts) {
        const q = { x0: lx, x1: lx + w, y0: y - 10, y1: y + 2 };
        if (q.x0 < x0 - 2 || q.x1 > W - 2) continue;
        if (!hits(q)) { pick = { anc, tx, y, q, row }; break; }
      }
    }
    if (!pick) { const y = yy - 8 - 6 * ROW; pick = { anc: 'middle', tx: Math.min(Math.max(mid, x0 + w / 2), W - w / 2), y, q: { x0: mid - w / 2, x1: mid + w / 2, y0: y - 10, y1: y + 2 }, row: 6 }; }
    boxes.push(pick.q); top = Math.min(top, pick.q.y0);
    if (pick.row > 0) { const lx = Math.min(Math.max(mid, pick.q.x0 + 2), pick.q.x1 - 2); g += `<line x1="${lx}" x2="${mid}" y1="${pick.y + 2}" y2="${yy - 4}" stroke="${col}" stroke-width="0.8" opacity=".6"/>`; }
    g += `<text x="${pick.tx}" y="${pick.y}" font-size="11" fill="${col}" text-anchor="${pick.anc}">${esc(it.label)}</text>`;
  }
  if (top < 4) { const dy = 4 - top; g = g.replace(/^<svg viewBox="0 0 (\d+) (\d+)"/, (m0, w0, h0) => `<svg viewBox="0 ${-dy} ${w0} ${+h0 + dy}"`); }
  return g + '</svg>';
}
function ampHTML(seq, a, b, marks) {
  // marks: [{start,end,cls}] 0-based inclusive; render seq[a..b]
  const cls = new Array(b - a + 1).fill('');
  for (const m of marks) for (let i = Math.max(a, m.start); i <= Math.min(b, m.end); i++) cls[i - a] += ' ' + m.cls;
  let out = '', cur = null, buf = '';
  for (let i = a; i <= b; i++) {
    const c = cls[i - a].trim();
    if (c !== cur) { if (buf) out += cur ? `<span class="${cur}">${buf}</span>` : buf; buf = ''; cur = c; }
    buf += seq[i];
  }
  if (buf) out += cur ? `<span class="${cur}">${buf}</span>` : buf;
  return out;
}
const sTm = t => (t > 0 ? f1(t) : '–');
function primerRow(name, a, extra = '') {
  return `<tr><td>${esc(name)}</td><td class="sq">${extra || esc(a.seq)}</td><td>${a.len}</td><td>${f1(a.tm)}</td><td>${f1(a.gc)}</td><td>${sTm(a.hairpinTm)}</td><td>${sTm(a.selfDimerTm)}</td></tr>`;
}
const PT_HEAD = '<thead><tr><th>Primer</th><th>Sequence 5′→3′</th><th>nt</th><th>Tm °C</th><th>GC %</th><th>Hairpin Tm °C</th><th>Self-dimer Tm °C</th></tr></thead>';

/* ---------- results ---------- */
function render() {
  const out = $('out'), R = S.result;
  if (!R) { out.innerHTML = ''; return; }
  const { res, o, seq } = R;
  if (res.error) { out.innerHTML = `<div class="reshead"><h2>No design yet</h2></div><p class="err">${esc(res.error)}</p>`; return; }
  if (o.mode === 'tarms') return renderTarms(res, o, seq);
  const pairs = res.pairs;
  if (!pairs.length) {
    out.innerHTML = `<div class="reshead"><h2>No primer pair found</h2></div><p>Nothing fitted, even with the rules relaxed. Try a wider product size range, a wider Tm or GC range, or a longer template.</p>`;
    S.csv = ''; return;
  }
  const rules = o.rules, cond = o.cond;
  const A = pairs.map(p => {
    const fa = PD.analyze(p.f.seq, rules, cond), ra = PD.analyze(p.r.seq, rules, cond), pc = PD.pairChecks(fa, ra, rules, cond);
    fa.start = p.f.start; fa.end = p.f.end; ra.start = p.r.start; ra.end = p.r.end;
    const off = [PD.offTargets(p.f.seq, seq, p.f.end - 9), PD.offTargets(p.r.seq, seq, p.r.start)];
    pc.checks.push({ id: 'off', label: 'Other binding sites in this template', status: off[0] + off[1] === 0 ? 'pass' : 'warn', value: `F ${off[0]}, R ${off[1]}`,
      why: 'Counts other places in your sequence that match the last 10 bases of a primer. Zero is best. Check the whole genome in Primer-BLAST before ordering.' });
    let pa = null;
    if (p.probe) {
      const mean = (fa.tm + ra.tm) / 2;
      pa = PD.analyze(p.probe.seq, Object.assign({}, rules, { gcMin: 30, gcMax: 80 }), cond, { lenRange: [18, 30], tmRange: [mean + 6, mean + 12], clamp: false });
      pa.checks.push({ id: 'g5', label: 'No G at the 5′ end', status: p.probe.seq[0] === 'G' ? 'fail' : 'pass', value: 'starts with ' + p.probe.seq[0],
        why: 'A G next to the reporter dye quenches its signal, even after the probe is cut.' });
      const nC = (p.probe.seq.match(/C/g) || []).length, nG = (p.probe.seq.match(/G/g) || []).length;
      pa.checks.push({ id: 'cg', label: 'More C than G', status: nC >= nG ? 'pass' : 'warn', value: `${nC} C, ${nG} G`,
        why: 'Probes with more C than G give better signal, so the page picks the strand that has more C.' });
      pa.checks.push({ id: 'gap', label: 'Distance from forward primer', status: p.probe.gap <= 30 ? 'pass' : 'warn', value: p.probe.gap + ' nt',
        why: 'A probe close to the forward primer is cut early in each extension, giving a strong signal.' });
    }
    return { p, fa, ra, pc, pa };
  });
  S.A = A;
  const sel = Math.min(S.sel, A.length - 1), x = A[sel], p = x.p;
  const ampSeq = seq.slice(p.f.start, p.r.end + 1);
  const ta = Math.round(Math.min(x.fa.tm, x.ra.tm) - 3);
  const items = [{ start: p.f.start, end: p.f.end, strand: 1, kind: 'f', label: 'F' }, { start: p.r.start, end: p.r.end, strand: -1, kind: 'r', label: 'R' }];
  if (p.probe) items.push({ start: p.probe.start, end: p.probe.end, strand: p.probe.strand, kind: 'p', label: 'Probe' });
  const juncs = o.junctions || null;
  A.forEach(a => { a.is = isPair(seq, a.p.f.seq, a.p.r.seq, a.p.f.start, a.p.r.end); });
  const lanes = A.map((a, i) => ({ label: 'Pair ' + (i + 1), bands: a.is.res.products.length ? a.is.res.products.map(q => q.size) : [a.p.size] }));
  const modeName = { pcr: 'conventional PCR', sybr: 'SYBR Green qPCR', taqman: 'TaqMan qPCR', rt: 'RT-PCR' }[o.mode];
  const marks = [{ start: p.f.start, end: p.f.end, cls: 'f' }, { start: p.r.start, end: p.r.end, cls: 'r' }];
  if (p.probe) marks.push({ start: p.probe.start, end: p.probe.end, cls: 'p' });
  if (R.variant) marks.push({ start: R.variant.pos - 1, end: R.variant.pos - 2 + R.variant.ref.length, cls: 'v' });
  let jnote = '';
  if (p.jn) {
    jnote = p.jn.primer === 'between'
      ? `The primers sit in different exons with the junction after base ${fmt(p.jn.J + 1)} between them. Genomic DNA would also contain the intron, so its product is much longer or absent.`
      : `The ${p.jn.primer === 'F' ? 'forward' : 'reverse'} primer sits across the exon junction after base ${fmt(p.jn.J + 1)}, so it can only bind spliced cDNA, not genomic DNA.`;
  }
  A.forEach(a => { a.qc = qcOf([...a.fa.checks, ...a.ra.checks, ...a.pc.checks, ...(a.pa ? a.pa.checks : [])], !a.is.hit, a.is.extra > 0); });
  const allPass = x.qc.f;
  out.innerHTML = `
  <div class="reshead"><h2>${A.length} primer pair${A.length > 1 ? 's' : ''} for ${esc(modeName)}</h2>
    <div class="tools"><label class="chk"><input type="checkbox" id="explain" ${document.body.classList.contains('explain') ? 'checked' : ''}> Explanations</label>
    <button id="copyCsv">Copy CSV</button><button id="copyTxt">Copy primers</button></div></div>
  ${res.relaxed ? '<div class="notice">No pair met every rule, so these are the closest options. Failed checks are marked; consider changing the rules or the template.</div>' : ''}
  <div class="pairs" role="group" aria-label="Choose a primer pair">${A.map((a, i) => `<button data-sel="${i}" aria-pressed="${i === sel}" class="qcbtn ${a.qc.st}" aria-label="Pair ${i + 1}, ${a.p.size} bp, ${QC_WORD[a.qc.st]}">${qcIcon(a.qc.st, 18)}Pair ${i + 1} · ${a.p.size} bp</button>`).join('')}</div>
  <div class="fig">
    <div class="figbox"><h3>Where pair ${sel + 1} binds on your ${fmt(seq.length)} bp template</h3>${mapSVG(seq, items, juncs, R.variant)}</div>
    <div class="figbox"><h3>Expected gel from in silico PCR, 2% agarose</h3>${gelSVG(lanes, 'Simulated gel of all primer pairs')}</div>
  </div>
  <div class="card">
    <div class="qcline">${qcBadge(x.qc)}<span><b>Pair ${sel + 1}</b>: ${x.qc.n - x.qc.f - x.qc.w} of ${x.qc.n} QC checks passed${x.qc.w ? `, ${x.qc.w} to check` : ''}${x.qc.f ? `, ${x.qc.f} failed` : ''}, including the in silico PCR.</span></div>
    <div class="facts">
      <div><b>${p.size} bp</b>product, ${fmt(p.f.start + 1)}–${fmt(p.r.end + 1)}</div>
      <div><b>${ta} °C</b>suggested annealing start</div>
      <div><b>${f1(x.pc.dTm)} °C</b>Tm gap</div>
      ${o.mode === 'sybr' || o.mode === 'rt' ? `<div><b>~${f1(PD.productTm(ampSeq, o.cond))} °C</b>expected melt peak (rough)</div>` : ''}
    </div>
    ${jnote ? `<p>${esc(jnote)}</p>` : ''}
    <div class="scroll"><table class="stack">${PT_HEAD}<tbody>${primerRow('Forward', x.fa)}${primerRow('Reverse', x.ra)}${x.pa ? primerRow('Probe', x.pa) : ''}</tbody></table></div>
    <p class="small">Hairpin and self-dimer Tm: the temperature at which half the primers are folded or paired (limit 47 °C, as in Primer3). Positions count from 1 on the sequence you pasted. Anneal 3–5 °C below the lower primer Tm, then adjust with a gradient.</p>
    <div class="cols">
      <div><h3>Forward primer</h3>${checkList(x.fa.checks)}</div>
      <div><h3>Reverse primer</h3>${checkList(x.ra.checks)}</div>
      <div><h3>The pair together</h3>${checkList(x.pc.checks)}</div>
      ${x.pa ? `<div><h3>TaqMan probe</h3>${checkList(x.pa.checks)}<p class="small">Label the 5′ end with a reporter (such as FAM) and the 3′ end with a quencher.</p></div>` : ''}
    </div>
    ${isPairHTML(x.is, seq, p.size)}
    ${genomeLinks(p.f.seq, p.r.seq, o.mode === 'rt' && p.jn && p.jn.primer !== 'between' ? 'A primer that sits across an exon junction should give no genomic product; that is the point of the design.' : o.mode === 'rt' ? 'On the genome, primers in different exons give a longer product that includes the intron.' : '')}
    <details style="margin-top:12px"><summary style="min-height:44px;cursor:pointer">Amplicon sequence (${p.size} bp)</summary>
      <p class="small">Forward site in red, reverse site in blue${p.probe ? ', probe underlined' : ''}${R.variant ? ', variant boxed' : ''}.</p>
      <div class="amp">${ampHTML(seq, p.f.start, p.r.end, marks)}</div>
      <button id="copyAmp" style="margin-top:8px">Copy amplicon</button>
    </details>
  </div>`;
  // CSV
  const rows = [['Pair', 'Primer', 'Sequence', 'Length', 'Start', 'End', 'Tm_C', 'GC_pct', 'Hairpin_Tm_C', 'SelfDimer_Tm_C', 'Product_bp']];
  A.forEach((a, i) => {
    rows.push([i + 1, 'Forward', a.fa.seq, a.fa.len, a.p.f.start + 1, a.p.f.end + 1, f1(a.fa.tm), f1(a.fa.gc), sTm(a.fa.hairpinTm), sTm(a.fa.selfDimerTm), a.p.size]);
    rows.push([i + 1, 'Reverse', a.ra.seq, a.ra.len, a.p.r.end + 1, a.p.r.start + 1, f1(a.ra.tm), f1(a.ra.gc), sTm(a.ra.hairpinTm), sTm(a.ra.selfDimerTm), a.p.size]);
    if (a.pa) rows.push([i + 1, 'Probe', a.pa.seq, a.pa.len, a.p.probe.start + 1, a.p.probe.end + 1, f1(a.pa.tm), f1(a.pa.gc), sTm(a.pa.hairpinTm), sTm(a.pa.selfDimerTm), a.p.size]);
  });
  S.csv = rows.map(r => r.join(',')).join('\n');
  S.txt = A.map((a, i) => `Pair ${i + 1} (${a.p.size} bp)\nF: 5'-${a.fa.seq}-3'\nR: 5'-${a.ra.seq}-3'` + (a.pa ? `\nProbe: 5'-${a.pa.seq}-3'` : '')).join('\n\n');
  S.amp = ampSeq;
  bindResults();
}

function renderTarms(res, o, seq) {
  const out = $('out'), sets = res.sets || [];
  if (!sets.length) {
    out.innerHTML = `<div class="reshead"><h2>No T-ARMS set found</h2></div><p>No four-primer set fitted. Try a longer flanking sequence (at least 300 bp each side), a wider outer product range, or a smaller allele band minimum.</p>`;
    S.csv = ''; return;
  }
  const sel = Math.min(S.sel, sets.length - 1), s = sets[sel], rules = o.rules, cond = o.cond, v = S.result.variant;
  const an = (pr, inner) => { const a = PD.analyze(pr.seq, rules, cond, inner ? { clamp: false, lenRange: [Math.max(15, rules.lenMin - 3), Math.max(rules.lenMax + 5, 30)], tmRange: [rules.tmMin, rules.tmMax + 5], skipGC: true } : { tmRange: [rules.tmMin, rules.tmMax + 5] }); return a; };
  const FO = an(s.fo), RO = an(s.ro), FI = an(s.fi, true), RI = an(s.ri, true);
  for (const [a, pr] of [[FI, s.fi], [RI, s.ri]]) {
    a.tm = pr.tm; const c = a.checks.find(k => k.id === 'tm'), lo = rules.tmMin, hi = rules.tmMax + 5;
    c.value = f1(pr.tm) + ' °C (matching allele)'; c.status = pr.tm >= lo && pr.tm <= hi ? 'pass' : (pr.tm >= lo - 2 && pr.tm <= hi + 2 ? 'warn' : 'fail');
  }
  const X = s.alleleF, Y = s.alleleR, gen = [`${X}/${X}`, `${X}/${Y}`, `${Y}/${Y}`];
  const fiP = seq.slice(s.fi.start, v.pos - 1) + v.ref, riP = PD.rc(v.ref + seq.slice(v.pos, s.ri.end + 1));
  const v0 = v.pos - 1, prs = [{ name: 'Outer F', seq: s.fo.seq }, { name: 'Outer R', seq: s.ro.seq }, { name: 'Inner F', seq: s.fi.seq }, { name: 'Inner R', seq: s.ri.seq }];
  const onAllele = al => PD.inSilicoPCR(prs, seq.slice(0, v0) + al + seq.slice(v0 + 1), { maxMM: Math.max(1, S.isMM), protect: 1, maxSize: 4000 }).products;
  const pX = onAllele(X), pY = onAllele(Y);
  const expX = q => (q.fwd === 'Outer F' && q.rev === 'Outer R' && q.size === s.outer) || (q.fwd === 'Inner F' && q.rev === 'Outer R' && q.size === s.bandF);
  const expY = q => (q.fwd === 'Outer F' && q.rev === 'Outer R' && q.size === s.outer) || (q.fwd === 'Outer F' && q.rev === 'Inner R' && q.size === s.bandR);
  const okX = pX.length === 2 && pX.every(expX), okY = pY.length === 2 && pY.every(expY);
  const sz = ps => ps.map(q => q.size);
  const lanes = [{ label: gen[0], bands: sz(pX) }, { label: gen[1], bands: [...new Set([...sz(pX), ...sz(pY)])] }, { label: gen[2], bands: sz(pY) }];
  const items = [{ start: s.fo.start, end: s.fo.end, strand: 1, kind: 'f', label: 'Outer F' }, { start: s.ro.start, end: s.ro.end, strand: -1, kind: 'r', label: 'Outer R' },
    { start: s.fi.start, end: s.fi.end, strand: 1, kind: 'f', label: 'Inner F (' + X + ')' }, { start: s.ri.start, end: s.ri.end, strand: -1, kind: 'r', label: 'Inner R (' + Y + ')' }];
  // inner primers on their own row
  items[2].y = 22; items[3].y = 22;
  const mmTxt = (pr, al, oth) => `${pr.termCls} terminal mismatch against the ${oth} allele, so a ${pr.extraCls} extra mismatch was added`;
  const notes = [
    { label: 'Tm spread across all four primers', status: s.spread <= 5 ? 'pass' : 'warn', value: f1(s.spread) + ' °C', why: 'All four primers work in one tube at one annealing temperature, so their Tm values should be close.' },
    { label: 'Strongest primer-dimer among the four', status: s.worstDimerTm > PD.STRUCT_TM_MAX ? 'fail' : s.worstDimerTm > 40 ? 'warn' : 'pass', value: s.worstDimerTm > 0 ? `Tm ${f1(s.worstDimerTm)} °C, ΔG ${f1(s.worstDimer)} kcal/mol` : 'none found', why: `With four primers there are six possible pairings; none should have a dimer Tm above ${PD.STRUCT_TM_MAX} °C.` },
    { label: 'Allele bands separate on a gel', status: 'pass', value: `${s.bandF} vs ${s.bandR} bp`, why: 'The two allele-specific bands must differ enough in size to tell apart on 2–3% agarose.' },
    { label: 'Control band', status: 'pass', value: s.outer + ' bp', why: 'The outer primers always make this band. It shows the PCR worked, even if one allele is missing.' }
  ];
  const qc = qcOf([...notes, ...FO.checks, ...RO.checks, ...FI.checks, ...RI.checks], !(okX && okY), false);
  out.innerHTML = `
  <div class="reshead"><h2>T-ARMS-PCR set for ${esc(v.label)} (${esc(v.ref)}&gt;${esc(v.alt)})</h2>
    <div class="tools"><label class="chk"><input type="checkbox" id="explain" ${document.body.classList.contains('explain') ? 'checked' : ''}> Explanations</label>
    <button id="copyCsv">Copy CSV</button><button id="copyTxt">Copy primers</button></div></div>
  ${s.relaxed ? '<div class="notice">No set met every rule, so this is the closest option. Failed checks are marked.</div>' : ''}
  <div class="pairs" role="group" aria-label="Choose a primer set">${sets.map((x, i) => `<button data-sel="${i}" aria-pressed="${i === sel}">Set ${i + 1} · ${x.bandF}/${x.bandR} bp</button>`).join('')}</div>
  <div class="fig">
    <div class="figbox"><h3>Where set ${sel + 1} binds (inner primers on the top row)</h3>${mapSVG(seq, items, null, v)}</div>
    <div class="figbox"><h3>Expected gel for each genotype (in silico PCR)</h3>${gelSVG(lanes, 'Simulated gel for the three genotypes')}</div>
  </div>
  <div class="card">
    <div class="qcline">${qcBadge(qc)}<span><b>Set ${sel + 1}</b>: ${qc.n - qc.f - qc.w} of ${qc.n} QC checks passed${qc.w ? `, ${qc.w} to check` : ''}${qc.f ? `, ${qc.f} failed` : ''}, including the in silico PCR on both alleles.</span></div>
    <div class="facts">
      <div><b>${s.outer} bp</b>control band (outer F + outer R)</div>
      <div><b>${s.bandF} bp</b>${esc(X)} allele (inner F + outer R)</div>
      <div><b>${s.bandR} bp</b>${esc(Y)} allele (outer F + inner R)</div>
      <div><b>${Math.round(Math.min(FO.tm, RO.tm, FI.tm, RI.tm) - 3)} °C</b>suggested annealing start</div>
    </div>
    <div class="scroll"><table class="stack">${PT_HEAD}<tbody>${primerRow('Outer forward', FO)}${primerRow('Outer reverse', RO)}${primerRow('Inner forward (' + X + ')', FI, seqHTML(s.fi.display))}${primerRow('Inner reverse (' + Y + ')', RI, seqHTML(s.ri.display))}</tbody></table></div>
    <p class="small">Lower-case red letters are the deliberate mismatches. The 3′ base of each inner primer is the SNP base it detects. Inner primer Tm is for the matching allele. Ye et al. suggest an inner:outer primer ratio around 10:1 if the control band is too strong.</p>
    <p class="why">Inner forward: ${esc(mmTxt(s.fi, X, Y))}. Inner reverse: ${esc(mmTxt(s.ri, Y, X))}. The extra mismatch makes the wrong allele fail more cleanly than the SNP base alone.</p>
    <div class="insilico"><h3>Confirm the products: in silico PCR</h3>
      <p class="why">The page runs a virtual PCR with all four primers on two copies of your sequence, one carrying each allele. Only the last base of each primer must match, so the deliberate mismatch is allowed, but an inner primer whose 3′ end misses the allele gives no product.</p>
      ${isControls(true)}
      <p>${okX && okY ? badge('pass') + ' <b>Each allele gives the control band and its own band, as designed.</b>' : badge('warn') + ' <b>The virtual PCR found products that differ from the design.</b> Check the tables below.'}</p>
      <div class="cols"><div><h3>${esc(X)} allele template</h3>${prodTable(pX, expX)}</div><div><h3>${esc(Y)} allele template</h3>${prodTable(pY, expY)}</div></div>
    </div>
    ${genomeLinks(s.fo.seq, s.ro.seq, 'These buttons check the outer pair (the control band).')}
    <div class="genome"><h3>Check the allele bands in the genome</h3>
      <p class="why">UCSC needs the last 15 bases of each primer to match perfectly, so these buttons send each inner primer without its deliberate mismatch and with the reference base (${esc(v.ref)}) at its 3′ end. One product of the right size shows the primer binds at this one site.</p>
      <div class="tools"><a class="linkbtn" href="${ucscUrl(fiP, s.ro.seq)}" target="_blank" rel="noopener">UCSC: inner F + outer R (${s.bandF} bp)</a>
      <a class="linkbtn" href="${ucscUrl(s.fo.seq, riP)}" target="_blank" rel="noopener">UCSC: outer F + inner R (${s.bandR} bp)</a></div>
      <p class="small">Inner F as tested: <span class="sq">${esc(fiP)}</span><br>Inner R as tested: <span class="sq">${esc(riP)}</span></p></div>
    <div class="cols">
      <div><h3>The set together</h3>${checkList(notes)}</div>
      <div><h3>Outer forward</h3>${checkList(FO.checks)}</div>
      <div><h3>Outer reverse</h3>${checkList(RO.checks)}</div>
      <div><h3>Inner forward</h3>${checkList(FI.checks)}</div>
      <div><h3>Inner reverse</h3>${checkList(RI.checks)}</div>
    </div>
  </div>`;
  const rows = [['Set', 'Primer', 'Sequence', 'Length', 'Tm_C', 'GC_pct', 'Band_bp']];
  sets.forEach((x, i) => {
    rows.push([i + 1, 'Outer forward', x.fo.seq, x.fo.seq.length, f1(x.fo.tm), f1(x.fo.gc), x.outer]);
    rows.push([i + 1, 'Outer reverse', x.ro.seq, x.ro.seq.length, f1(x.ro.tm), f1(x.ro.gc), x.outer]);
    rows.push([i + 1, 'Inner forward ' + x.alleleF, x.fi.display, x.fi.seq.length, f1(x.fi.tm), f1(x.fi.gc), x.bandF]);
    rows.push([i + 1, 'Inner reverse ' + x.alleleR, x.ri.display, x.ri.seq.length, f1(x.ri.tm), f1(x.ri.gc), x.bandR]);
  });
  S.csv = rows.map(r => r.join(',')).join('\n');
  S.txt = sets.map((x, i) => `Set ${i + 1}: control ${x.outer} bp, ${x.alleleF} ${x.bandF} bp, ${x.alleleR} ${x.bandR} bp\nOuter F: 5'-${x.fo.seq}-3'\nOuter R: 5'-${x.ro.seq}-3'\nInner F (${x.alleleF}): 5'-${x.fi.display}-3'\nInner R (${x.alleleR}): 5'-${x.ri.display}-3'`).join('\n\n');
  bindResults();
}

function copy(text, btn) {
  const done = ok => { const t = btn.textContent; btn.textContent = ok ? 'Copied' : 'Select and copy'; setTimeout(() => btn.textContent = t, 1600); };
  const fallback = () => { const ta = document.createElement('textarea'); ta.value = text; document.body.appendChild(ta); ta.select(); let ok = false; try { ok = document.execCommand('copy'); } catch (e) {} ta.remove(); done(ok); };
  if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(() => done(true), fallback); else fallback();
}
function bindResults() {
  const ex = $('explain'); if (ex) ex.addEventListener('change', () => { document.body.classList.toggle('explain', ex.checked); store.set('explain', ex.checked); });
  document.querySelectorAll('[data-sel]').forEach(b => b.addEventListener('click', () => { S.sel = +b.dataset.sel; S.tab === 'check' ? renderCheck() : render(); }));
  const rer = () => S.tab === 'check' ? renderCheck() : render();
  const mm = $('isMM'), pr = $('isProt'), db = $('isDb');
  if (mm) mm.addEventListener('change', () => { S.isMM = +mm.value; store.set('isMM', S.isMM); rer(); });
  if (pr) pr.addEventListener('change', () => { S.isProt = +pr.value; store.set('isProt', S.isProt); rer(); });
  if (db) db.addEventListener('change', () => { S.isDb = db.value; store.set('isDb', S.isDb); rer(); });
  document.querySelectorAll('a.pb').forEach(a => a.addEventListener('click', () => { try { navigator.clipboard.writeText(a.dataset.copy.replace(/\\n/g, '\n')); } catch (e) {} }));
  const c1 = $('copyCsv'), c2 = $('copyTxt'), c3 = $('copyAmp');
  if (c1) c1.addEventListener('click', () => copy(S.csv, c1));
  if (c2) c2.addEventListener('click', () => copy(S.txt, c2));
  if (c3) c3.addEventListener('click', () => copy(S.amp, c3));
}

/* ---------- check my primers ---------- */
function checkPrimers() {
  $('msg').textContent = '';
  const cl = s => s.toUpperCase().replace(/[^ACGTU]/g, '').replace(/U/g, 'T');
  const F = cl($('cF').value), R = cl($('cR').value), P = cl($('cP').value);
  if (F.length < 10 && R.length < 10) { $('msg').textContent = 'Paste at least one primer of 10 bases or more.'; return; }
  S.check = { F, R, P }; renderCheck(); setStatus('done', `Check finished at ${clock()}`);
}
function renderCheck() {
  const c = S.check, out = $('out'); if (!c) { out.innerHTML = ''; return; }
  const rules = readRules(), cond = readCond(), seq = S.parsed && S.parsed.seq;
  const fa = c.F.length >= 10 ? PD.analyze(c.F, rules, cond) : null, ra = c.R.length >= 10 ? PD.analyze(c.R, rules, cond) : null;
  const pc = fa && ra ? PD.pairChecks(fa, ra, rules, cond) : null;
  let pa = null;
  if (c.P.length >= 10) {
    const mean = fa && ra ? (fa.tm + ra.tm) / 2 : rules.tmOpt;
    pa = PD.analyze(c.P, Object.assign({}, rules, { gcMin: 30, gcMax: 80 }), cond, { lenRange: [18, 30], tmRange: [mean + 6, mean + 12], clamp: false });
    pa.checks.push({ id: 'g5', label: 'No G at the 5′ end', status: c.P[0] === 'G' ? 'fail' : 'pass', value: 'starts with ' + c.P[0], why: 'A G next to the reporter dye quenches its signal.' });
  }
  let bind = '', items = [], size = null;
  if (seq && fa && ra) {
    const fi = seq.indexOf(fa.seq), ri = seq.indexOf(PD.rc(ra.seq));
    if (fi >= 0 && ri > fi) {
      size = ri + ra.len - fi;
      items = [{ start: fi, end: fi + fa.len - 1, strand: 1, kind: 'f', label: 'F' }, { start: ri, end: ri + ra.len - 1, strand: -1, kind: 'r', label: 'R' }];
      bind = `<p>Both primers match the template exactly. Product: <b>${size} bp</b>, positions ${fmt(fi + 1)}–${fmt(ri + ra.len)}.</p>`;
    } else bind = `<p class="small">The primers were not found as an exact forward/reverse pair in the loaded template${fi < 0 ? ' (forward not found)' : ''}${ri < 0 ? ' (reverse not found as its reverse complement)' : ''}.</p>`;
  }
  let isHtml = '';
  if (fa && ra) {
    if (seq) {
      const x = PD.inSilicoPCR([{ name: 'F', seq: fa.seq }, { name: 'R', seq: ra.seq }], seq, { maxMM: S.isMM, protect: S.isProt });
      const exp = q => items.length && q.fwd === 'F' && q.rev === 'R' && q.start === items[0].start && q.end === items[1].end;
      const ex = x.products.filter(q => !exp(q)).length;
      isHtml = `<div class="insilico"><h3>In silico PCR on your template</h3><p class="why">Every product the two primers could make on your sequence, both strands, up to 4 kb.</p>${isControls(false)}
        <p>${x.products.length === 0 ? badge('fail') + ' <b>No product</b> with these settings.' : x.products.length === 1 ? badge('pass') + ` <b>One product of ${x.products[0].size} bp.</b>` : badge('warn') + ` <b>${x.products.length} possible products.</b>`}</p>${prodTable(x.products, q => x.products.length === 1 || exp(q))}</div>`;
      void ex;
    }
    isHtml += genomeLinks(fa.seq, ra.seq, '');
  }
  const blocks = [];
  if (fa) blocks.push(`<div><h3>Forward primer</h3>${checkList(fa.checks)}</div>`);
  if (ra) blocks.push(`<div><h3>Reverse primer</h3>${checkList(ra.checks)}</div>`);
  if (pc) blocks.push(`<div><h3>The pair together</h3>${checkList(pc.checks)}</div>`);
  if (pa) blocks.push(`<div><h3>Probe</h3>${checkList(pa.checks)}</div>`);
  const fails = [fa, ra, pa].filter(Boolean).flatMap(a => a.checks).concat(pc ? pc.checks : []).filter(x => x.status === 'fail').length;
  const cq = qcOf([fa, ra, pa].filter(Boolean).flatMap(a => a.checks).concat(pc ? pc.checks : []));
  out.innerHTML = `<div class="reshead"><h2>${fails ? fails + ' check' + (fails > 1 ? 's' : '') + ' failed' : 'Your primers pass the main checks'}</h2>${qcBadge(cq)}
    <div class="tools"><label class="chk"><input type="checkbox" id="explain" ${document.body.classList.contains('explain') ? 'checked' : ''}> Explanations</label></div></div>
    ${items.length ? `<div class="fig"><div class="figbox"><h3>Where they bind</h3>${mapSVG(seq, items, null, S.variant)}</div><div class="figbox"><h3>Expected gel</h3>${gelSVG([{ label: 'Product', bands: [size] }], 'Simulated gel')}</div></div>` : ''}
    <div class="card">${bind}
    <div class="scroll"><table class="stack">${PT_HEAD}<tbody>${fa ? primerRow('Forward', fa) : ''}${ra ? primerRow('Reverse', ra) : ''}${pa ? primerRow('Probe', pa) : ''}</tbody></table></div>
    <div class="cols">${blocks.join('')}</div>${isHtml}</div>`;
  bindResults();
}

/* ---------- tabs and wiring ---------- */
function setTab(t) {
  S.tab = t; $('tab-design').setAttribute('aria-pressed', t === 'design'); $('tab-check').setAttribute('aria-pressed', t === 'check');
  $('designOnly').classList.toggle('hide', t !== 'design'); $('checkOnly').classList.toggle('hide', t !== 'check');
  $('msg').textContent = '';
  if (t === 'check') { if (!S.check && S.A && S.A[0]) { $('cF').value = S.A[0].fa.seq; $('cR').value = S.A[0].ra.seq; S.check = { F: S.A[0].fa.seq, R: S.A[0].ra.seq, P: '' }; } renderCheck(); }
  else render();
}
$('tab-design').addEventListener('click', () => setTab('design'));
$('tab-check').addEventListener('click', () => setTab('check'));
['paste', 'acc', 'rs'].forEach(k => $('src-' + k).addEventListener('click', () => setSrc(k)));
$('ex1').addEventListener('click', () => { $('seq').value = example1(); $('mut').value = ''; onSeq(); });
$('ex3').addEventListener('click', () => { $('seq').value = example3(); $('mut').value = ''; S.snp = null; onSeq(); });
$('ex2').addEventListener('click', () => { const e = example2(); $('seq').value = e.text; $('mut').value = ''; S.snp = null; onSeq(); $('juncs').value = e.juncs; $('m-rt').checked = true; setMode('rt'); });
['acc', 'accFrom', 'accTo'].forEach(k => $(k).addEventListener('input', accLink));
$('rsAuto').addEventListener('click', autoRs);
$('accAuto').addEventListener('click', autoAcc);
$('rsid').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); autoRs(); } });
$('acc').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); autoAcc(); } });
$('rsid').addEventListener('input', () => { rsLink(); if (S.snp && S.snp.id.toLowerCase() !== $('rsid').value.trim().toLowerCase()) { S.snp = null; $('rsStep2').classList.add('hide'); } });
$('flank').addEventListener('change', flankLink);
$('seq').addEventListener('input', onSeq);
$('mut').addEventListener('input', refreshVariant);
$('cds').addEventListener('input', () => { $('cds').dataset.touched = '1'; refreshVariant(); });
$('altSel').addEventListener('change', refreshVariant);
document.querySelectorAll('input[name=mode]').forEach(r => r.addEventListener('change', () => { if (r.checked) setMode(r.value); }));
[...RULE_IDS, 'clamp'].forEach(k => $(k).addEventListener('input', ruleSummary));
$('resetRules').addEventListener('click', () => { setDefaults(); ruleSummary(); });
$('go').addEventListener('click', () => run());
$('cGo').addEventListener('click', checkPrimers);

// start clean: no sequence, no results, default settings
setDefaults();
document.body.classList.add('explain');
$('seq').value = '';
onSeq();
setMode('pcr', true);
ruleSummary();
showEmpty();
$('clearAll').addEventListener('click', clearAll);
$('copyCite').addEventListener('click', () => copy($('citeText').textContent, $('copyCite')));
}
