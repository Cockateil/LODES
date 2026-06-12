/* ============================================================
   lodes.js — LODES/MSⁿ logic engine for sodiated hexose
   tri- & tetrasaccharides (Glc / Man / Gal).

   Faithful to: Ni, Hsu, Liew, Huang & Tsai (2020),
   "Modern Mass Spectrometry Techniques for Oligosaccharide
   Structure Determination: Logically Derived Sequence Tandem
   Mass Spectrometry...", Comprehensive Glycoscience 2nd ed.

   Mass scheme ([M+Na]+, nominal):  m/z(n) = 162·n + 41
     n=1→203  n=2→365  n=3→527  n=4→689
   Reducing-end retro-aldol neutral losses → linkage:
     1→2 : −120   1→3 : −90   1→4 : −60   1→6 : −60,−90,−120
   ============================================================ */
(function (global) {
  'use strict';

  var SUP = { 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶' };
  function mz(n) { return 162 * n + 41; }
  var RED_LOSS = { 2: [120], 3: [90], 4: [60], 6: [60, 90, 120] };
  var DB = 'Match to the monosaccharide/disaccharide CID database (Fig. 6 Glc, Fig. 22 Man) → linkage + anomeric configuration.';

  function lvl(pathLen) { return 'MS' + (SUP[pathLen + 1] || ('^' + (pathLen + 1))); }
  function S(path, purpose, diagnostic, compare, kind) {
    return { level: lvl(path.length), path: path, purpose: purpose,
             diagnostic: diagnostic, compare: compare || '', kind: kind || 'determine' };
  }
  // peel reducing sugars: m/z(k) →(−18)→ →(−144)→ … down to the disaccharide 365
  function peel(startN) {
    var p = [mz(startN)], cur = startN;
    while (cur > 2) { p.push(mz(cur) - 18); p.push(mz(cur) - 144 - 18); cur--; }
    return p; // ends at 365
  }
  function pIons(n, pos) { return RED_LOSS[pos].map(function (L) { return mz(n) - L; }); }
  function fmtList(a) { return a.join(', '); }
  function ar(p) { return p.map(function (m) { return 'm/z ' + m; }).join(' → '); }

  /* ---------------- MS² diagnostic ion table ---------------- */
  function ms2Ions(n, redChildren) {
    var ions = [];
    ions.push({ mz: mz(n) - 18, label: 'Dehydration (−H₂O)',
      meaning: 'Loss of H₂O from the reducing-end sugar. Relative intensity encodes the reducing-end anomericity (high for α, low for β at 1→3/1→4).' });
    if (redChildren.length === 1) {
      var pos = redChildren[0].pos;
      RED_LOSS[pos].forEach(function (L) {
        ions.push({ mz: mz(n) - L, label: 'Cross-ring P (−' + L + ')',
          meaning: linkageFromLoss(L, pos) });
      });
    } else {
      ions.push({ mz: '—', label: 'Cross-ring P: absent / weak',
        meaning: 'No clean P ladder → the reducing-end sugar carries more than one glycosidic bond (branched at the reducing end).' });
      ions.push({ mz: '305 / 275 / 245', label: 'Cross-ring Q',
        meaning: 'Cross-ring cleavage through two glycosidic bonds of the branched reducing sugar; the surviving Q ion identifies the branch positions.' });
    }
    ions.push({ mz: 365, label: 'Disaccharide (B/Y glycosidic)',
      meaning: 'Glycosidic cleavage releasing a constituent disaccharide. Selected and re-fragmented for database matching.' });
    if (n === 4) ions.push({ mz: 527, label: 'Trisaccharide (B/Y glycosidic)',
      meaning: 'Larger glycosidic fragment; useful for peeling toward interior disaccharides.' });
    return ions;
  }
  function linkageFromLoss(L, pos) {
    var map = { 120: '1→2', 90: '1→3', 60: '1→4' };
    if (pos === 6) return 'For a 1→6 reducing linkage all three losses (−60/−90/−120) appear in ≈4:2:1.';
    return 'Neutral loss of ' + L + ' Da → reducing-end linkage is ' + map[L] + '.';
  }

  /* ---------------- reusable: branched trisaccharide ----------------
     Two glycosidic bonds on the reducing sugar. `base` = trisaccharide
     precursor m/z (527). `prefix` = path to reach it (e.g. peel of an
     outer sugar for tetra type II). Returns array of stages.          */
  function branchedTri(bondA, bondB, base, prefix) {
    prefix = prefix || [];
    function path() { return prefix.concat(Array.prototype.slice.call(arguments)); }
    var bonds = [bondA, bondB].sort(function (a, b) { return a.pos - b.pos; });
    var set = bonds.map(function (b) { return b.pos; }).join(',');
    var byPos = {}; bonds.forEach(function (b) { byPos[b.pos] = b; });
    var st = [];

    if (set === '2,4' || set === '2,6') {
      var hi = set === '2,4' ? 4 : 6;
      st.push(S(path(base), 'Classify branch',
        'No cross-ring P ladder; cross-ring Q ions m/z 305 and/or 245 → branched (1→2, 1→' + hi + ').',
        'Cross-ring Q pattern.'));
      st.push(S(path(base, 305),
        'Anomeric config. of the 1→' + hi + ' bond (and 1→4 vs 1→6: m/z 287 appears only for 1→4)',
        'CID of m/z 305 → B/Y ion intensities (m/z 143/185).', 'Compare Fig. 8.'));
      st.push(S(path(base, 245),
        'Anomeric config. of the 1→2 bond',
        'CID of m/z 245 → efficiency of m/z 185 generation (α > β).', 'Compare Fig. 11.'));
      st.push(S(path(base, 365), 'Cross-check both arms',
        'CID of m/z 365 is the sum of the two arm disaccharides; isolate the unknown by the subtraction method.',
        'Subtraction vs database.', 'confirm'));
    } else if (set === '3,6') {
      st.push(S(path(base), 'Classify branch',
        'No cross-ring P; single cross-ring Q ion m/z 275 → branched (1→3, 1→6).', 'Cross-ring Q = m/z 275.'));
      st.push(S(path(base, 365, 305), 'Anomeric config. of the 1→6 bond',
        'CID of m/z 305 → B/Y intensities.', 'Compare Fig. 8.'));
      st.push(S(path(base, 365), 'Anomeric config. of the 1→3 bond',
        'CID of m/z 365 (mixed disaccharides) → subtraction method.', 'Subtraction vs database.'));
    } else if (set === '4,6') {
      st.push(S(path(base), 'Classify branch',
        'Cross-ring P ion m/z 467 present but no m/z 347/365 in its CID → branched (1→4, 1→6).',
        'P = m/z 467, branched.'));
      st.push(S(path(base, 467, 305), 'Anomeric config. of the 1→4 / 1→6 bonds',
        'CID of m/z 305 → B/Y intensities (m/z 287 distinguishes 1→4).', 'Compare Fig. 8.'));
      st.push(S(path(base, 365), 'Cross-check via subtraction',
        'CID of m/z 365 (sum of arms) → subtraction method for the remaining anomer.',
        'Subtraction vs database.', 'confirm'));
    } else if (set === '2,3') {
      st.push(S(path(base), 'Classify branch',
        'No cross-ring P and no Q; m/z 245 appears in the CID of m/z 365 → branched (1→2, 1→3).',
        'm/z 245 in 365 CID.'));
      st.push(S(path(base, 365, 245), 'Anomeric config. of the 1→2 bond',
        'Efficiency of m/z 185 from m/z 245 (α > β).', 'Compare Fig. 11.'));
      st.push(S(path(base, 365), 'Anomeric config. of the 1→3 bond',
        'CID of m/z 365 → subtraction method.', 'Subtraction vs database.'));
    } else if (set === '3,4') {
      st.push(S(path(base), 'Classify branch',
        'No cross-ring P and no Q; m/z 305 appears in the CID of m/z 365 → branched (1→3, 1→4).',
        'm/z 305 in 365 CID.'));
      st.push(S(path(base, 365, 305), 'Anomeric config. of the 1→4 bond',
        'CID of m/z 305 → B/Y intensities.', 'Compare Fig. 8.'));
      st.push(S(path(base, 365), 'Anomeric config. of the 1→3 bond',
        'CID of m/z 365 → subtraction method.', 'Subtraction vs database.'));
    } else {
      // identical positions — not a real structure
      st.push(S(path(base), 'Invalid branch',
        'The two reducing-end branches were given the same linkage position — choose distinct positions.', '', 'confirm'));
    }
    return st;
  }

  /* ---------------- reducing-bond anomeric config (linear) ----------------
     resolves the glycosidic anomer of the reducing-end bond using the
     cross-ring P route, given its linkage `pos` and oligo size n.       */
  function reducingAnomerStage(n, pos) {
    var P = pIons(n, pos);
    if (pos === 4 || pos === 6) {
      var p1 = (pos === 4) ? P[0] : P[0]; // 467 (tetra 629)
      return S([mz(n), p1, 305],
        'Anomeric config. of the reducing-end 1→' + pos + ' bond',
        'CID of the cross-ring product down to m/z 305 → B/Y intensities (cis/α gives strong m/z 143/185).',
        'Compare Fig. 8' + (n === 4 ? ' (precursor path per Fig. 24)' : '') + '.');
    }
    if (pos === 2) {
      return S([mz(n), P[0], 245],
        'Anomeric config. of the reducing-end 1→2 bond',
        'Efficiency of m/z 185 generation from m/z 245 at NCE 20–35 % (α > β).',
        'Compare Fig. 11' + (n === 4 ? ' (precursor path per Fig. 24)' : '') + '.');
    }
    // pos === 3
    return S([mz(n), 365],
      'Anomeric config. of the reducing-end 1→3 bond',
      'CID of m/z 365 is the sum of two disaccharides; isolate the 1→3 arm by the subtraction method.',
      'Subtraction vs database.');
  }

  /* ---------------- main analyzer ---------------- */
  function analyze(tree) {
    var Glycan = global.Glycan;
    var name = Glycan.name(tree);
    var n = 0; (function c(nd) { n++; nd.children.forEach(function (k) { c(k.node); }); })(tree);
    var red = tree.children; // glycosidic bonds on the reducing-end sugar
    var stages = [], topo = {}, notes = [];

    if (n === 3 && red.length === 1) {                          /* ---- linear trisaccharide ---- */
      var b12 = red[0], b23 = b12.node.children[0];
      var p1 = b12.pos, p2 = b23.pos;
      topo = { type: 'tri-linear', label: 'Linear trisaccharide' };
      stages.push(S([527], 'Determine the reducing-end linkage & confirm linear',
        ms2LinearText(3, p1), 'Cross-ring fragments P (Fig. 15).'));
      if (p1 === 4) stages.push(S([527, 467],
        'Confirm linear (vs branched 1→4,1→6)',
        'm/z 347 and/or 365 appear in this CID only for the linear isomer.', 'Fig. 15, MS³(2).', 'confirm'));
      stages.push(S(peel(3), 'Identify the non-reducing disaccharide (sugars 2–3)',
        'Peels the reducing sugar (−18 then −144), leaving the intact non-reducing disaccharide for matching.',
        DB + (inSet(p2, [3, 4]) ? ' Also fixes the reducing-bond anomer (sugar-2 anomericity).' : '')));
      if (inSet(p2, [3, 4])) {
        notes.push('Because the sugar 2–3 linkage is 1→' + p2 + ', the anomeric configurations of BOTH glycosidic bonds are read from the single disaccharide CID above.');
      } else {
        stages.push(reducingAnomerStage(3, p1));
        notes.push('A 1→' + p2 + ' linkage at sugars 2–3 hides the reducing-sugar anomericity, so an extra CID is required for the reducing-end bond.');
      }
      if (p1 === 4 || p1 === 6) stages.push(S([527, 467, 365], 'Cross-check',
        'Independent path to the non-reducing disaccharide via the cross-ring fragment.', 'Fig. 15, MS⁴(2).', 'confirm'));
      else if (p1 === 3) stages.push(S([527, 437, 365], 'Cross-check',
        'Independent path to the non-reducing disaccharide.', 'Fig. 15, MS⁴(4).', 'confirm'));

    } else if (n === 3 && red.length === 2) {                   /* ---- branched trisaccharide ---- */
      topo = { type: 'tri-branched', label: 'Branched trisaccharide (branch at reducing end)' };
      stages = branchedTri(red[0], red[1], 527, []);

    } else if (n === 4 && red.length === 1 && red[0].node.children.length === 1) {  /* ---- tetra I ---- */
      var c12 = red[0], c23 = c12.node.children[0], c34 = c23.node.children[0];
      var q1 = c12.pos, q3 = c34.pos;
      topo = { type: 'tetra-I', label: 'Type I tetrasaccharide (linear)' };
      stages.push(S([689], 'Determine the reducing-end linkage & assign group A',
        ms2LinearText(4, q1), 'Cross-ring fragments P (Fig. 21).'));
      stages.push(S([689, 629], 'Confirm type I (linear, vs type II branch)',
        'm/z 365 / 509 / 527 appear in the successive CID only for the linear (type I) chain.',
        'Fig. 21 / Fig. 24.', 'confirm'));
      stages.push(S(peel(4), 'Identify the non-reducing disaccharide (sugars 3–4)',
        'Peels two reducing sugars to expose the terminal disaccharide intact.',
        DB + (inSet(q3, [3, 4]) ? ' Also fixes the sugar 2–3 anomer.' : '')));
      stages.push(S([689, 671, 527, 365], 'Identify the middle disaccharide (sugars 2–3)',
        'Peel one reducing sugar, then glycosidic cleavage gives a mixed m/z 365 — resolve with the subtraction method.',
        'Subtraction vs database (Fig. 24).'));
      stages.push(reducingAnomerStage(4, q1));
      notes.push('Type I is solved by successively peeling the reducing end and reading each exposed disaccharide; interior disaccharides use the subtraction method.');

    } else if (n === 4 && red.length === 1 && red[0].node.children.length === 2) {  /* ---- tetra II ---- */
      var d12 = red[0], s2 = d12.node, br = s2.children; // two branches on sugar 2
      topo = { type: 'tetra-II', label: 'Type II tetrasaccharide (branch at non-reducing end)' };
      stages.push(S([689], 'Determine the reducing-end linkage & assign group A',
        ms2LinearText(4, d12.pos), 'Cross-ring fragments P (Fig. 21).'));
      stages.push(S([689, 671, 527], 'Distinguish type II from type I',
        'Peel sugar 1 to expose the sugars 2–3–4 trisaccharide; absence of its cross-ring P ladder (m/z 467/437/407) and a strong Q ion → branch on sugar 2 (type II).',
        'Fig. 27.'));
      branchedTri(br[0], br[1], 527, [689, 671]).slice(1).forEach(function (s) { stages.push(s); });
      stages.push(reducingAnomerStage(4, d12.pos));
      notes.push('Type II reduces to a branched-trisaccharide problem on sugars 2–3–4 once the reducing sugar is peeled.');

    } else if (n === 4 && red.length === 2) {                   /* ---- tetra III ---- */
      topo = { type: 'tetra-III', label: 'Type III tetrasaccharide (one branch at reducing end)' };
      var arms = red.slice().sort(function (a, b) { return b.node.children.length - a.node.children.length; });
      var diArm = arms[0], monoArm = arms[1]; // diArm has a child
      stages.push(S([689], 'Assign group B (branch at the reducing end)',
        'No cross-ring P ladder; cross-ring Q ions present (e.g. m/z 437 for a 1→3 / 1→6 reducing branch) → group B (type III or IV).',
        'Cross-ring Q (Fig. 21).'));
      stages.push(S([689, 671], 'Distinguish type III from type IV',
        'm/z 365 and 347 appear (a disaccharide arm exists) → type III, not type IV.',
        'Fig. 29.'));
      stages.push(S([689, 671, 527, 509, 365], 'Identify the disaccharide arm (sugars 3–4)',
        'Isolate the branch that carries the disaccharide and match it.',
        DB + (diArm.node.children[0] && inSet(diArm.node.children[0].pos, [3, 4]) ? ' Also fixes that arm’s reducing anomer.' : '')));
      stages.push(S([689, 671, 527, 365], 'Anomeric configs. of the two reducing-end branches',
        'CID of m/z 365 combines the two arms; resolve each branch anomer with the subtraction method.',
        'Subtraction vs database (Fig. 29).'));
      notes.push('One reducing-end branch carries a single sugar (1→' + monoArm.pos + '), the other a disaccharide (1→' + diArm.pos + ').');

    } else if (n === 4 && red.length === 3) {                   /* ---- tetra IV ---- */
      topo = { type: 'tetra-IV', label: 'Type IV tetrasaccharide (two branches at reducing end)' };
      var positions = red.map(function (r) { return r.pos; }).sort();
      stages.push(S([689], 'Assign group B & recognise type IV',
        'No cross-ring P; cross-ring Q is weak and absent of m/z 365/347 (no disaccharide arm) → type IV. Only a (1→2, 1→4, 1→6) reducing sugar undergoes cross-ring cleavage.',
        'Cross-ring Q (Fig. 21).'));
      stages.push(S([689, 305], 'Anomeric config. of the 1→4 / 1→6 branches',
        'CID of cross-ring products down to m/z 305 → B/Y intensities (m/z 287 marks 1→4).',
        'Compare Fig. 8 + subtraction.'));
      stages.push(S([689, 245], 'Anomeric config. of the 1→2 branch',
        'Efficiency of m/z 185 from m/z 245 (α > β).', 'Compare Fig. 11.'));
      notes.push('All three arms are single sugars at positions 1→' + positions.join(', 1→') + ' on the reducing sugar; anomers are resolved arm-by-arm with the subtraction method.');

    } else {
      topo = { type: 'unknown', label: 'Unsupported topology' };
      stages.push(S([mz(n)], 'Unsupported', 'This builder covers Na⁺ hexose tri- and tetrasaccharides.', '', 'confirm'));
    }

    return {
      name: name, n: n, topology: topo,
      precursor: mz(n),
      ms2: ms2Ions(n, red),
      stages: stages, notes: notes
    };
  }

  function inSet(v, arr) { return arr.indexOf(v) !== -1; }
  function ms2LinearText(n, pos) {
    var P = pIons(n, pos);
    if (pos === 6) return 'Cross-ring P ions ' + fmtList(P.map(function (m) { return 'm/z ' + m; })) +
      ' in ≈4:2:1 → reducing-end linkage 1→6.';
    var lk = { 2: '1→2', 3: '1→3', 4: '1→4' }[pos];
    var amb = (pos === 4) ? ' (also consistent with a branched 1→4,1→6 — resolved next)' : '';
    return 'Cross-ring P ion m/z ' + P[0] + ' (loss of ' + RED_LOSS[pos][0] + ') → reducing-end linkage ' + lk + amb + '.';
  }

  global.LODES = { analyze: analyze, mz: mz, RED_LOSS: RED_LOSS, peel: peel, pIons: pIons };
  if (typeof module !== 'undefined' && module.exports) module.exports = global.LODES;
})(typeof window !== 'undefined' ? window : globalThis);
