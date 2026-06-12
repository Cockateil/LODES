/* ============================================================
   builder.js — wires the interactive glycan builder to the
   Glycan model and the LODES sequence engine.
   ============================================================ */
(function () {
  'use strict';
  var Glycan = window.Glycan, LODES = window.LODES;
  var T = Glycan.TEMPLATES;
  var SUGARS = ['Glc', 'Man', 'Gal'];
  var POSITIONS = [2, 3, 4, 6];

  // default bond values per template (chosen to match the paper presets)
  var DEFAULTS = {
    'tri-linear':  { sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [4, 'a'], b2: [6, 'a'] } },
    'tri-branched':{ sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [6, 'a'], b2: [4, 'a'] } },
    'tetra-I':     { sugars: { S1: 'Man', S2: 'Man', S3: 'Man', S4: 'Man' }, bonds: { b1: [6, 'a'], b2: [3, 'a'], b3: [2, 'a'] } },
    'tetra-II':    { sugars: { S1: 'Man', S2: 'Man', S3: 'Man', S4: 'Man' }, bonds: { b1: [6, 'a'], b2: [6, 'a'], b3: [3, 'a'] } },
    'tetra-III':   { sugars: { S1: 'Man', S2: 'Man', S3: 'Man', S4: 'Man' }, bonds: { b1: [6, 'a'], b2: [3, 'a'], b3: [2, 'a'] } },
    'tetra-IV':    { sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc', S4: 'Glc' }, bonds: { b1: [2, 'a'], b2: [4, 'a'], b3: [6, 'a'] } }
  };

  var PRESETS = [
    { label: 'α-Glc-(1→6)-α-Glc-(1→4)-Glc', tpl: 'tri-linear', sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [4, 'a'], b2: [6, 'a'] } },
    { label: 'β-Glc-(1→4)-β-Glc-(1→3)-Glc', tpl: 'tri-linear', sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [3, 'b'], b2: [4, 'b'] } },
    { label: 'β-Glc-(1→2)-β-Glc-(1→2)-Glc', tpl: 'tri-linear', sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [2, 'b'], b2: [2, 'b'] } },
    { label: 'α-Glc-(1→6)-(α-Glc-(1→4))-Glc', tpl: 'tri-branched', sugars: { S1: 'Glc', S2: 'Glc', S3: 'Glc' }, bonds: { b1: [6, 'a'], b2: [4, 'a'] } },
    { label: 'α-Man-(1→2)-α-Man-(1→3)-α-Man-(1→6)-Man', tpl: 'tetra-I', sugars: { S1: 'Man', S2: 'Man', S3: 'Man', S4: 'Man' }, bonds: { b1: [6, 'a'], b2: [3, 'a'], b3: [2, 'a'] } },
    { label: 'α-Man-(1→2)-α-Man-(1→3)-(α-Man-(1→6))-Man', tpl: 'tetra-III', sugars: { S1: 'Man', S2: 'Man', S3: 'Man', S4: 'Man' }, bonds: { b1: [6, 'a'], b2: [3, 'a'], b3: [2, 'a'] } }
  ];

  var $ = function (id) { return document.getElementById(id); };
  function el(tag, cls, html) { var e = document.createElement(tag); if (cls) e.className = cls; if (html != null) e.innerHTML = html; return e; }
  function opt(v, t, sel) { return '<option value="' + v + '"' + (sel ? ' selected' : '') + '>' + t + '</option>'; }

  function buildTemplateSelect() {
    var s = $('template');
    Object.keys(T).forEach(function (k) { s.appendChild(el('option', null, T[k].label)).value = k; });
  }

  // render the sugar + bond controls for the current template, using `state` defaults
  function renderControls(state) {
    var tpl = T[state.tpl];
    var sc = $('sugarControls'); sc.innerHTML = '';
    tpl.sugars.forEach(function (sid, i) {
      var f = el('div', 'field');
      f.appendChild(el('label', null, 'Sugar ' + (i + 1) + (i === 0 ? ' (reducing end)' : '')));
      var sel = el('select'); sel.id = 'sugar-' + sid;
      sel.innerHTML = SUGARS.map(function (su) { return opt(su, sugarName(su), state.sugars[sid] === su); }).join('');
      sel.addEventListener('change', update);
      f.appendChild(sel); sc.appendChild(f);
    });
    var bc = $('bondControls'); bc.innerHTML = '';
    tpl.bonds.forEach(function (bn) {
      var card = el('div', 'bond-card');
      card.appendChild(el('div', 'bhead', bn.desc));
      var row = el('div', 'bond-row');
      var d = state.bonds[bn.id] || [4, 'a'];
      var pos = el('select'); pos.id = 'pos-' + bn.id;
      pos.innerHTML = POSITIONS.map(function (p) { return opt(p, '1→' + p, d[0] === p); }).join('');
      pos.addEventListener('change', update);
      var an = el('select'); an.id = 'an-' + bn.id;
      an.innerHTML = [opt('a', 'α (alpha)', d[1] === 'a'), opt('b', 'β (beta)', d[1] === 'b')].join('');
      an.addEventListener('change', update);
      row.appendChild(pos); row.appendChild(an); card.appendChild(row); bc.appendChild(card);
    });
  }

  function sugarName(s) { return ({ Glc: 'Glucose (Glc)', Man: 'Mannose (Man)', Gal: 'Galactose (Gal)' })[s]; }

  function currentState() {
    var tpl = T[$('template').value];
    var sugars = {}, bonds = {};
    tpl.sugars.forEach(function (sid) { sugars[sid] = $('sugar-' + sid).value; });
    tpl.bonds.forEach(function (bn) { bonds[bn.id] = [parseInt($('pos-' + bn.id).value, 10), $('an-' + bn.id).value]; });
    return { tpl: $('template').value, sugars: sugars, bonds: bonds };
  }

  function assemble(state) {
    var tpl = T[state.tpl];
    var bmap = {};
    Object.keys(state.bonds).forEach(function (id) { bmap[id] = { pos: state.bonds[id][0], anomer: state.bonds[id][1] }; });
    return tpl.assemble(state.sugars, bmap);
  }

  function update() {
    var state = currentState();
    var tree = assemble(state);
    var R = LODES.analyze(tree);

    $('structName').textContent = R.name;
    $('precursorInfo').innerHTML = 'Sodiated precursor [M+Na]⁺ = <span class="mz">m/z ' + R.precursor +
      '</span> &nbsp;·&nbsp; ' + R.topology.label;
    $('glycanStage').innerHTML = Glycan.renderSVG(tree);

    // branch validation
    var warn = $('warn'); warn.innerHTML = '';
    var redPos = tree.children.map(function (c) { return c.pos; });
    if (redPos.length > 1 && new Set(redPos).size !== redPos.length) {
      warn.innerHTML = '<div class="callout amber"><span class="tag">Check structure</span> Two branches on the reducing-end sugar share the same linkage position (1→' + redPos[0] + '). A real glycan needs distinct positions — change one to get a valid LODES sequence.</div>';
    }

    // MS2 table
    var tb = $('ms2Body'); tb.innerHTML = '';
    R.ms2.forEach(function (ion) {
      var tr = el('tr');
      tr.innerHTML = '<td class="mzcell">' + (typeof ion.mz === 'number' ? ('m/z ' + ion.mz) : ion.mz) +
        '</td><td><strong>' + ion.label + '</strong></td><td class="small">' + ion.meaning + '</td>';
      tb.appendChild(tr);
    });

    // sequence
    var seq = $('sequence'); seq.innerHTML = '';
    R.stages.forEach(function (s, i) {
      var st = el('div', 'seq-stage');
      var pathHtml = s.path.map(function (m, j) {
        return (j ? '<span class="arrow">→</span>' : '') + 'm/z&nbsp;' + m;
      }).join('') + '<span class="arrow">→</span>fragments';
      st.innerHTML =
        '<div class="sh"><span class="lvl' + (s.kind === 'confirm' ? ' confirm' : '') + '">' + s.level +
        (s.kind === 'confirm' ? ' · check' : '') + '</span>' +
        '<span class="pathline">' + pathHtml + '</span></div>' +
        '<div class="sb"><p><span class="lab">Determines</span><br>' + s.purpose + '</p>' +
        '<p><span class="lab">Read-out</span><br>' + s.diagnostic + '</p>' +
        (s.compare ? '<p><span class="lab">Compare</span><br>' + s.compare + '</p>' : '') + '</div>';
      seq.appendChild(st);
    });

    // step count
    var det = R.stages.filter(function (s) { return s.kind !== 'confirm'; }).length;
    $('seqSummary').innerHTML = '<strong>' + R.stages.length + '</strong> CID measurements proposed (' +
      det + ' to determine, ' + (R.stages.length - det) + ' to cross-check). Deepest stage: <strong>' +
      R.stages.map(function (s) { return s.path.length + 1; }).reduce(function (a, b) { return Math.max(a, b); }, 2) +
      '</strong>-fold MSⁿ.';

    // notes
    var nt = $('notes');
    nt.innerHTML = R.notes.length ? ('<ul>' + R.notes.map(function (x) { return '<li>' + x + '</li>'; }).join('') + '</ul>') : '';
  }

  function applyState(state) {
    $('template').value = state.tpl;
    renderControls(state);
    update();
  }

  function buildPresets() {
    var box = $('presets');
    PRESETS.forEach(function (p) {
      var b = el('button', null, p.label);
      b.addEventListener('click', function () { applyState({ tpl: p.tpl, sugars: p.sugars, bonds: p.bonds }); });
      box.appendChild(b);
    });
  }

  function init() {
    buildTemplateSelect();
    buildPresets();
    $('template').addEventListener('change', function () {
      var tpl = $('template').value;
      applyState({ tpl: tpl, sugars: DEFAULTS[tpl].sugars, bonds: DEFAULTS[tpl].bonds });
    });
    applyState({ tpl: 'tri-linear', sugars: DEFAULTS['tri-linear'].sugars, bonds: DEFAULTS['tri-linear'].bonds });
  }

  document.addEventListener('DOMContentLoaded', init);
})();
