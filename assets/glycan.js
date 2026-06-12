/* ============================================================
   glycan.js — glycan data model, condensed nomenclature, and
   SNFG-style SVG rendering. Hexoses only (Glc / Man / Gal).
   Tree convention: root node = reducing-end sugar (sugar 1).
   node  = { sugar:'Glc'|'Man'|'Gal', children:[ link ] }
   link  = { pos:2|3|4|6, anomer:'a'|'b', node:<node> }
   ============================================================ */
(function (global) {
  'use strict';

  var SUGAR_COLOR = { Glc: '#0072BC', Man: '#00A651', Gal: '#FFD400' };
  var SUGAR_TEXTC = { Glc: '#ffffff', Man: '#ffffff', Gal: '#1a1a1a' };

  function node(sugar, children) { return { sugar: sugar, children: children || [] }; }
  function link(bond, child) { return { pos: bond.pos, anomer: bond.anomer, node: child }; }
  function sym(a) { return a === 'a' ? 'α' : 'β'; } // α / β

  /* ---- templates: shape of each selectable topology ---- */
  var TEMPLATES = {
    'tri-linear': {
      n: 3, label: 'Trisaccharide — linear', sugars: ['S1', 'S2', 'S3'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end bond (sugar 1–2)' },
        { id: 'b2', desc: 'Bond sugar 2–3' }
      ],
      assemble: function (s, b) {
        return node(s.S1, [link(b.b1, node(s.S2, [link(b.b2, node(s.S3))]))]);
      }
    },
    'tri-branched': {
      n: 3, label: 'Trisaccharide — branched (at reducing end)', sugars: ['S1', 'S2', 'S3'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end branch A (sugar 1–S2)' },
        { id: 'b2', desc: 'Reducing-end branch B (sugar 1–S3)' }
      ],
      assemble: function (s, b) {
        return node(s.S1, [link(b.b1, node(s.S2)), link(b.b2, node(s.S3))]);
      }
    },
    'tetra-I': {
      n: 4, label: 'Tetrasaccharide — type I (linear)', sugars: ['S1', 'S2', 'S3', 'S4'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end bond (sugar 1–2)' },
        { id: 'b2', desc: 'Bond sugar 2–3' },
        { id: 'b3', desc: 'Bond sugar 3–4' }
      ],
      assemble: function (s, b) {
        return node(s.S1, [link(b.b1, node(s.S2, [link(b.b2, node(s.S3, [link(b.b3, node(s.S4))]))]))]);
      }
    },
    'tetra-II': {
      n: 4, label: 'Tetrasaccharide — type II (branch at non-reducing end)', sugars: ['S1', 'S2', 'S3', 'S4'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end bond (sugar 1–2)' },
        { id: 'b2', desc: 'Branch on sugar 2 → S3' },
        { id: 'b3', desc: 'Branch on sugar 2 → S4' }
      ],
      assemble: function (s, b) {
        return node(s.S1, [link(b.b1, node(s.S2, [link(b.b2, node(s.S3)), link(b.b3, node(s.S4))]))]);
      }
    },
    'tetra-III': {
      n: 4, label: 'Tetrasaccharide — type III (one branch at reducing end)', sugars: ['S1', 'S2', 'S3', 'S4'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end branch → S2 (single-sugar arm)' },
        { id: 'b2', desc: 'Reducing-end branch → S3 (start of disaccharide arm)' },
        { id: 'b3', desc: 'Bond sugar 3–4 (on the disaccharide arm)' }
      ],
      assemble: function (s, b) {
        // disaccharide arm listed first so the condensed name uses it as the main chain
        return node(s.S1, [link(b.b2, node(s.S3, [link(b.b3, node(s.S4))])), link(b.b1, node(s.S2))]);
      }
    },
    'tetra-IV': {
      n: 4, label: 'Tetrasaccharide — type IV (two branches at reducing end)', sugars: ['S1', 'S2', 'S3', 'S4'],
      bonds: [
        { id: 'b1', desc: 'Reducing-end branch → S2' },
        { id: 'b2', desc: 'Reducing-end branch → S3' },
        { id: 'b3', desc: 'Reducing-end branch → S4' }
      ],
      assemble: function (s, b) {
        return node(s.S1, [link(b.b1, node(s.S2)), link(b.b2, node(s.S3)), link(b.b3, node(s.S4))]);
      }
    }
  };

  /* ---- condensed nomenclature, e.g. α-Glc-(1→6)-α-Glc-(1→4)-Glc ---- */
  function inner(n, prefixAnomer) {
    var rootLabel = (prefixAnomer ? sym(prefixAnomer) + '-' : '') + n.sugar;
    if (!n.children.length) return rootLabel;
    var arms = n.children.map(function (c) {
      return inner(c.node, c.anomer) + '-(1→' + c.pos + ')';
    });
    var s = arms[0];
    for (var i = 1; i < arms.length; i++) s += '-(' + arms[i] + ')';
    s += '-' + rootLabel;
    return s;
  }
  function name(tree) { return inner(tree, null); }

  /* ---- list every glycosidic bond as {parentNum,childNum,pos,anomer,...} ---- */
  function numberAndBonds(tree) {
    var num = 1, bonds = [];
    (function walk(n) {
      n._num = num++;
      n.children.forEach(function (c) {
        walk(c.node);
        bonds.push({ pos: c.pos, anomer: c.anomer, parent: n, child: c.node });
      });
    })(tree);
    return bonds;
  }

  /* ---- SVG layout + render (reducing end on the RIGHT) ---- */
  function renderSVG(tree) {
    var DX = 96, DY = 66, R = 17, padX = 70, padY = 40;
    // depth from reducing root
    var maxDepth = 0;
    (function d(n, dep) { n._d = dep; if (dep > maxDepth) maxDepth = dep; n.children.forEach(function (c) { d(c.node, dep + 1); }); })(tree, 0);
    // rows by leaf order
    var leaf = 0;
    (function y(n) {
      if (!n.children.length) { n._row = leaf++; return n._row; }
      var rs = n.children.map(function (c) { return y(c.node); });
      n._row = rs.reduce(function (a, b) { return a + b; }, 0) / rs.length;
      return n._row;
    })(tree);
    var rows = Math.max(1, leaf);
    var W = (maxDepth + 1) * DX + padX * 2 - (DX - 2 * R);
    var H = rows * DY + padY * 2 - (DY - 2 * R);

    function X(n) { return padX + (maxDepth - n._d) * DX + R; }
    function Y(n) { return padY + n._row * DY + R; }

    var edges = '', nodes = '', labels = '';
    (function draw(n) {
      n.children.forEach(function (c) {
        var x1 = X(n), y1 = Y(n), x2 = X(c.node), y2 = Y(c.node);
        edges += '<line x1="' + x1 + '" y1="' + y1 + '" x2="' + x2 + '" y2="' + y2 +
          '" stroke="#5a6675" stroke-width="2"/>';
        var mx = (x1 + x2) / 2, my = (y1 + y2) / 2;
        labels += '<rect x="' + (mx - 26) + '" y="' + (my - 11) + '" width="52" height="20" rx="5" ' +
          'fill="#161b22" stroke="#2b3543"/>' +
          '<text x="' + mx + '" y="' + (my + 4) + '" text-anchor="middle" font-size="12.5" ' +
          'fill="#f0a35e" font-family="monospace">' + sym(c.anomer) + '1→' + c.pos + '</text>';
        draw(c.node);
      });
      var cx = X(n), cy = Y(n);
      nodes += '<circle cx="' + cx + '" cy="' + cy + '" r="' + R + '" fill="' + SUGAR_COLOR[n.sugar] +
        '" stroke="rgba(0,0,0,.45)" stroke-width="1.5"/>' +
        '<text x="' + cx + '" y="' + (cy + 4) + '" text-anchor="middle" font-size="11.5" font-weight="700" ' +
        'fill="' + SUGAR_TEXTC[n.sugar] + '" font-family="sans-serif">' + n.sugar + '</text>';
      if (n._d === 0) {
        labels += '<text x="' + cx + '" y="' + (cy + R + 16) + '" text-anchor="middle" font-size="10.5" ' +
          'fill="#7d8a99" font-family="sans-serif">reducing end</text>';
      }
    })(tree);

    return '<svg class="glycan-svg" viewBox="0 0 ' + Math.ceil(W) + ' ' + Math.ceil(H) +
      '" width="' + Math.ceil(W) + '" height="' + Math.ceil(H) + '" xmlns="http://www.w3.org/2000/svg">' +
      edges + labels + nodes + '</svg>';
  }

  global.Glycan = {
    TEMPLATES: TEMPLATES,
    node: node, link: link, sym: sym,
    name: name,
    bonds: numberAndBonds,
    renderSVG: renderSVG,
    SUGAR_COLOR: SUGAR_COLOR
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = global.Glycan;
})(typeof window !== 'undefined' ? window : globalThis);
