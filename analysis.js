/* Independent, dependency-free phylogenetics algorithms. Not PHYLIP source. */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.Phylo = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';
  const DNA = 'ACGTN?-';
  const PROTEIN = 'ACDEFGHIKLMNPQRSTVWY';
  const MAX_TAXA = 100, MAX_SITES = 100000, MAX_TEXT = 2 * 1024 * 1024;
  function fail(message) { throw new Error(message); }
  function checkText(text) {
    if (typeof text !== 'string') fail('Input must be text.');
    if (text.length > MAX_TEXT) fail('Input exceeds the 2 MiB text limit.');
    return text.replace(/^\uFEFF/, '');
  }
  function validateRecords(records, alphabet = 'dna') {
    if (!['dna', 'protein'].includes(alphabet)) fail('Unknown sequence alphabet.');
    if (!Array.isArray(records) || records.length < 2) fail('Please provide at least two sequences.');
    if (records.length > MAX_TAXA) fail('Please provide no more than 100 sequences.');
    if (records.some(r => !r || typeof r.name !== 'string' || !r.name.trim())) fail('Every sequence needs a name.');
    if (new Set(records.map(r => r.name)).size !== records.length) fail('Sequence names must be unique.');
    if (records.some(r => typeof r.sequence !== 'string' || !r.sequence.length)) fail('Sequences cannot be empty.');
    if (records.some(r => r.sequence.length !== records[0].sequence.length)) fail('Sequences must be aligned and have equal lengths.');
    if (records[0].sequence.length > MAX_SITES) fail('Please provide no more than 100000 aligned sites.');
    const allowed = alphabet === 'dna' ? DNA : PROTEIN + 'XBZJ?-';
    if (records.some(r => [...r.sequence].some(c => !allowed.includes(c)))) {
      fail(alphabet === 'dna' ? 'Only DNA bases A, C, G, T and missing characters N, ? or - are supported.' : 'Unsupported protein character. Use standard amino acids; X, B, Z, J, ?, - are treated as missing.');
    }
    return records;
  }
  function parseFasta(text, alphabet = 'dna') {
    text = checkText(text);
    const records = []; let current = null;
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim(); if (!line) continue;
      if (line.startsWith('>')) {
        const name = line.slice(1).trim();
        if (!name) fail('Every FASTA header needs a name.');
        current = { name, sequence: '' }; records.push(current);
      } else {
        if (!current) fail('Sequences must start with a FASTA header (>name).');
        current.sequence += line.replace(/\s/g, '').toUpperCase();
      }
    }
    return validateRecords(records, alphabet);
  }
  // Explicitly sequential PHYLIP. Interleaved layouts are rejected, not guessed.
  function parsePhylip(text, alphabet = 'dna') {
    const lines = checkText(text).split(/\r?\n/).filter(s => s.trim());
    const header = (lines.shift() || '').trim().match(/^(\d+)\s+(\d+)$/);
    if (!header) fail('PHYLIP header must contain taxon and site counts.');
    const count = Number(header[1]), sites = Number(header[2]);
    if (count < 2 || count > MAX_TAXA || sites < 1 || sites > MAX_SITES) fail('PHYLIP dimensions exceed supported limits.');
    const records = []; let index = 0;
    for (let i = 0; i < count; i++) {
      const line = lines[index++];
      if (!line) fail('PHYLIP sequence data is incomplete.');
      // Classic names occupy ten columns; relaxed names use whitespace.
      const strict = line.length > 10 && !/\s/.test(line[10]) && (/\s$/.test(line.slice(0, 10)) || !/\s/.test(line));
      let name, sequence;
      if (strict) { name = line.slice(0, 10).trim(); sequence = line.slice(10).replace(/\s/g, ''); }
      else {
        const match = line.trim().match(/^(\S+)\s+(.+)$/);
        if (!match) fail('Expected a PHYLIP name followed by sequence data.');
        name = match[1]; sequence = match[2].replace(/\s/g, '');
      }
      while (sequence.length < sites && index < lines.length) {
        const continuation = lines[index++];
        if (/\S\s+\S/.test(continuation.trim())) fail('Interleaved PHYLIP is not supported. Use sequential PHYLIP or FASTA.');
        sequence += continuation.replace(/\s/g, '');
      }
      if (sequence.length !== sites) fail('PHYLIP sequence length does not match the header; use sequential format.');
      records.push({name, sequence: sequence.toUpperCase()});
    }
    if (index !== lines.length) fail('Unexpected trailing PHYLIP data.');
    return validateRecords(records, alphabet);
  }
  function parseAlignment(text, alphabet = 'dna') {
    return checkText(text).trimStart().startsWith('>') ? parseFasta(text, alphabet) : parsePhylip(text, alphabet);
  }
  function fasta(records) { return records.map(r => `>${r.name}\n${r.sequence}`).join('\n') + '\n'; }
  function distance(a, b, model = 'p') {
    if (!['p', 'jc', 'k2p', 'protein-p', 'poisson'].includes(model)) fail('Unknown distance model.');
    const protein = model === 'protein-p' || model === 'poisson';
    if (typeof a !== 'string' || typeof b !== 'string' || !a.length || a.length !== b.length) fail('Distances require nonempty sequences of equal lengths.');
    const allowed = protein ? PROTEIN + 'XBZJ?-' : DNA;
    if ([...a, ...b].some(c => !allowed.includes(c))) fail('Unsupported character for this distance model.');
    let compared = 0, differences = 0, transitions = 0;
    for (let i = 0; i < a.length; i++) {
      const bases = protein ? PROTEIN : 'ACGT';
      if (!bases.includes(a[i]) || !bases.includes(b[i])) continue;
      compared++;
      if (a[i] !== b[i]) { differences++; if (['AG', 'GA', 'CT', 'TC'].includes(a[i] + b[i])) transitions++; }
    }
    if (!compared) fail('A pair of sequences has no comparable sites (no comparable DNA sites for DNA models).');
    const p = differences / compared;
    if (model === 'jc') {
      if (p >= .75) fail('Jukes–Cantor distance is undefined when 75% or more of comparable sites differ.');
      return p === 0 ? 0 : -.75 * Math.log1p(-4 * p / 3);
    }
    if (model === 'k2p') {
      const P = transitions / compared, Q = (differences - transitions) / compared;
      if (1 - 2 * P - Q <= 0 || 1 - 2 * Q <= 0) fail('Kimura 2-parameter distance is undefined at this divergence.');
      return p === 0 ? 0 : -.5 * Math.log1p(-2 * P - Q) - .25 * Math.log1p(-2 * Q);
    }
    if (model === 'poisson') {
      if (p >= 1) fail('Poisson distance is undefined when every comparable site differs.');
      return p === 0 ? 0 : -Math.log1p(-p);
    }
    return p;
  }
  function distanceMatrix(records, model = 'p') {
    validateRecords(records, ['protein-p', 'poisson'].includes(model) ? 'protein' : 'dna');
    if (!['p', 'jc', 'k2p', 'protein-p', 'poisson'].includes(model)) fail('Unknown distance model.');
    const matrix = records.map(() => records.map(() => 0));
    for (let i = 0; i < records.length; i++) for (let j = 0; j < i; j++) {
      matrix[i][j] = matrix[j][i] = distance(records[i].sequence, records[j].sequence, model);
    }
    return matrix;
  }
  function validateMatrix(names, matrix) {
    if (!Array.isArray(names) || names.length < 2 || names.length > MAX_TAXA || names.some(n => typeof n !== 'string' || !n.trim()) || new Set(names).size !== names.length) fail('Matrix needs 2–100 unique, nonempty taxon names.');
    if (!Array.isArray(matrix) || matrix.length !== names.length || matrix.some(row => !Array.isArray(row) || row.length !== names.length)) fail('Distance matrix must be square.');
    for (let i = 0; i < names.length; i++) for (let j = 0; j < names.length; j++) {
      if (!Number.isFinite(matrix[i][j]) || matrix[i][j] < 0) fail('Distances must be finite and nonnegative.');
      if (i === j && matrix[i][j] !== 0) fail('Distance matrix diagonal must be zero.');
      if (Math.abs(matrix[i][j] - matrix[j][i]) > 1e-9) fail('Distance matrix must be symmetric.');
    }
    return matrix;
  }
  function parseMatrix(text) {
    const lines = checkText(text).trim().split(/\r?\n/).filter(s => s.trim());
    if (!/^\d+$/.test(lines[0])) fail('Matrix must start with a taxon count.');
    const count = Number(lines.shift());
    if (lines.length !== count) fail('Matrix row count does not match the header.');
    const names = [], matrix = [];
    for (const line of lines) {
      const values = line.trim().split(/\s+/);
      names.push(values.shift());
      if (values.length !== count) fail('Use a full square distance matrix with whitespace-free names.');
      matrix.push(values.map(Number));
    }
    validateMatrix(names, matrix);
    return {names, matrix};
  }
  function formatNumber(value, places) {
    if(!Number.isFinite(value))fail('Cannot export a nonfinite number; rescale the input.');
    const fixed=value.toFixed(places);
    // Keep familiar exact short decimals, but never round a nonzero edge or
    // distance away or change an optimized likelihood on reimport.
    return Number(fixed)===value ? fixed : String(value);
  }
  function formatMatrix(names, matrix) {
    validateMatrix(names, matrix);
    if (names.some(n => /\s/.test(n))) fail('Matrix export requires whitespace-free names; rename FASTA headers first.');
    return names.length + '\n' + names.map((name, i) => name + '  ' + matrix[i].map(v => formatNumber(v,9)).join(' ')).join('\n') + '\n';
  }
  function upgma(names, matrix) {
    validateMatrix(names, matrix);
    let clusters = names.map(name => ({name, size: 1, height: 0}));
    let d = matrix.map(row => row.slice());
    while (clusters.length > 1) {
      let x = 0, y = 1;
      for (let i = 0; i < clusters.length; i++) for (let j = i + 1; j < clusters.length; j++) if (d[i][j] < d[x][y]) { x = i; y = j; }
      const a = clusters[x], b = clusters[y], height = d[x][y] / 2;
      const merged = {children: [a, b], height, size: a.size + b.size};
      const rest = clusters.map((_, i) => i).filter(i => i !== x && i !== y);
      const nextD = rest.map(i => rest.map(j => d[i][j]));
      const averages = rest.map(i => (d[x][i] * a.size + d[y][i] * b.size) / merged.size);
      nextD.forEach((row, i) => row.push(averages[i])); nextD.push([...averages, 0]);
      clusters = [...rest.map(i => clusters[i]), merged]; d = nextD;
    }
    return clusters[0];
  }
  function neighborJoining(names, matrix) {
    validateMatrix(names, matrix);
    let nodes = names.map(name => ({name})), d = matrix.map(row => row.slice());
    while (nodes.length > 2) {
      const n = nodes.length, sums = d.map(row => row.reduce((a, b) => a + b, 0));
      let x = 0, y = 1, best = Infinity;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const q = (n - 2) * d[i][j] - sums[i] - sums[j];
        if (q < best - 1e-12) { best = q; x = i; y = j; }
      }
      nodes[x].length = d[x][y] / 2 + (sums[x] - sums[y]) / (2 * (n - 2));
      nodes[y].length = d[x][y] - nodes[x].length;
      const merged = {children: [nodes[x], nodes[y]]};
      const rest = nodes.map((_, i) => i).filter(i => i !== x && i !== y);
      const distances = rest.map(i => (d[x][i] + d[y][i] - d[x][y]) / 2);
      const next = rest.map(i => rest.map(j => d[i][j]));
      next.forEach((row, i) => row.push(distances[i])); next.push([...distances, 0]);
      nodes = [...rest.map(i => nodes[i]), merged]; d = next;
    }
    nodes.forEach(n => { n.length = d[0][1] / 2; });
    return {children: nodes, unrooted: true};
  }
  function analyze(text, model = 'p', method = 'upgma') {
    if (!['upgma', 'nj'].includes(method)) fail('Unknown tree method.');
    const records = parseAlignment(text, ['protein-p', 'poisson'].includes(model) ? 'protein' : 'dna');
    const matrix = distanceMatrix(records, model);
    const names = records.map(r => r.name);
    const tree = method === 'nj' ? neighborJoining(names, matrix) : upgma(names, matrix);
    return {records, matrix, tree, sites: records[0].sequence.length, model, method};
  }
  // Dedicated serializer tracks the root independently of branch length availability.
  function writeNewick(tree) {
    function visit(node, parent) {
      const label = node.children ? '(' + node.children.map(c => visit(c, node)).join(',') + ')' + (node.support !== undefined ? node.support : node.label ? "'" + node.label.replace(/'/g, "''") + "'" : '') : "'" + node.name.replace(/'/g, "''") + "'";
      const length = node.length !== undefined ? node.length : parent && node.height !== undefined ? parent.height - node.height : undefined;
      return label + (length === undefined ? '' : ':' + formatNumber(Object.is(length, -0) ? 0 : length,6));
    }
    return visit(tree, null) + ';';
  }
  function parseNewick(text) {
    text = checkText(text); let pos = 0, leaves = 0;
    function skip() {
      while (pos < text.length) {
        if (/\s/.test(text[pos])) { pos++; continue; }
        if (text[pos] === '[') { const end = text.indexOf(']', pos); if (end < 0) fail('Unclosed Newick comment.'); pos = end + 1; continue; }
        break;
      }
    }
    function label() {
      skip(); let value = '';
      if (text[pos] === "'") {
        pos++;
        while (pos < text.length) {
          if (text[pos] === "'") { pos++; if (text[pos] === "'") { value += "'"; pos++; } else return value; }
          else value += text[pos++];
        }
        fail('Unclosed quoted Newick label.');
      }
      while (pos < text.length && !/[\s(),:;\[\]]/.test(text[pos])) value += text[pos++];
      return value;
    }
    function branch(depth) {
      if (depth > 200) fail('Newick nesting exceeds 200 levels.');
      skip(); const node = {};
      if (text[pos] === '(') {
        pos++; node.children = [branch(depth + 1)]; skip();
        while (text[pos] === ',') { pos++; node.children.push(branch(depth + 1)); skip(); }
        if (text[pos++] !== ')' || node.children.length < 2) fail('Invalid Newick group.');
        const name = label(); if (name) node.label = name;
      } else { node.name = label(); if (!node.name) fail('Newick leaf needs a name.'); if (++leaves > MAX_TAXA) fail('Newick exceeds 100 taxa.'); }
      skip();
      if (text[pos] === ':') {
        pos++; skip(); const start = pos;
        while (pos < text.length && !/[\s,);\[]/.test(text[pos])) pos++;
        const number = text.slice(start, pos);
        if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(number) || !Number.isFinite(Number(number))) fail('Invalid Newick branch length.');
        node.length = Number(number);
      }
      skip(); return node;
    }
    const trees = [];
    skip();
    while (pos < text.length) {
      leaves = 0; const tree = branch(0); skip();
      if (text[pos++] !== ';') fail('Newick tree must end with a semicolon.');
      const names = leafNames(tree);
      if (names.length < 2 || new Set(names).size !== names.length) fail('Newick trees need at least two unique taxa.');
      trees.push(tree); if (trees.length > 1000) fail('Please provide no more than 1000 trees.'); skip();
    }
    if (!trees.length) fail('Please provide a Newick tree.');
    return trees;
  }
  function leafNames(tree) { return tree.children ? tree.children.flatMap(leafNames) : [tree.name]; }
  const key = names => JSON.stringify([...names].sort());
  function sameTaxa(trees) {
    const names = leafNames(trees[0]).sort(), expected = key(names);
    if (trees.some(t => key(leafNames(t)) !== expected)) fail('All trees must contain the same unique taxa.');
    return names;
  }
  function clades(tree, unrooted = false) {
    const all = leafNames(tree).sort(), result = new Set();
    function visit(node) {
      if (!node.children) return [node.name];
      const names = node.children.flatMap(visit).sort();
      if (names.length > 1 && names.length < all.length) {
        if (unrooted) {
          const complement = all.filter(n => !names.includes(n));
          if (complement.length > 1) result.add(names.length < complement.length || (names.length === complement.length && key(names) < key(complement)) ? key(names) : key(complement));
        } else result.add(key(names));
      }
      return names;
    }
    visit(tree); return result;
  }
  function robinsonFoulds(a, b, unrooted = true) {
    sameTaxa([a, b]);
    const left = clades(a, unrooted), right = clades(b, unrooted);
    return [...left].filter(c => !right.has(c)).length + [...right].filter(c => !left.has(c)).length;
  }
  function consensus(trees, mode = 'majority') {
    if (!Array.isArray(trees) || !trees.length) fail('Consensus needs at least one tree.');
    if (!['majority', 'strict'].includes(mode)) fail('Unknown consensus mode.');
    const names = sameTaxa(trees), counts = new Map();
    for (const tree of trees) for (const c of clades(tree)) counts.set(c, (counts.get(c) || 0) + 1);
    const accepted = [...counts].filter(([, n]) => mode === 'strict' ? n === trees.length : n > trees.length / 2).map(([c, n]) => ({names: JSON.parse(c), support: +(100 * n / trees.length).toFixed(2)}));
    function build(group, support) {
      if (group.length === 1) return {name: group[0]};
      const inside = accepted.filter(c => c.names.length < group.length && c.names.every(n => group.includes(n)));
      const maximal = inside.filter(c => !inside.some(d => d.names.length > c.names.length && c.names.every(n => d.names.includes(n))));
      const covered = new Set(maximal.flatMap(c => c.names));
      const children = maximal.map(c => build(c.names, c.support)).concat(group.filter(n => !covered.has(n)).map(name => ({name})));
      return {children, ...(support === undefined ? {} : {support})};
    }
    return build(names);
  }
  function random(seed) {
    if (!Number.isInteger(seed) || seed < 1 || seed > 4294967295) fail('Seed must be an integer from 1 to 4294967295.');
    let state = seed >>> 0;
    return () => { state ^= state << 13; state ^= state >>> 17; state ^= state << 5; return (state >>> 0) / 4294967296; };
  }
  function resample(records, {replicates = 100, seed = 1, mode = 'bootstrap', fraction = .5, alphabet = 'dna'} = {}) {
    validateRecords(records, alphabet);
    if (!Number.isInteger(replicates) || replicates < 1 || replicates > 1000) fail('Replicates must be an integer from 1 to 1000.');
    if (!['bootstrap', 'jackknife'].includes(mode)) fail('Unknown resampling mode.');
    if (!Number.isFinite(fraction) || fraction <= 0 || fraction > 1) fail('Jackknife fraction must be greater than zero and at most one.');
    const sites = records[0].sequence.length;
    if (records.reduce((sum, r) => sum + r.name.length + sites + 3, 0) * replicates > 5000000) fail('Resampling exceeds the 5 million output-character limit.');
    const rng = random(seed), results = [];
    for (let r = 0; r < replicates; r++) {
      let columns;
      if (mode === 'bootstrap') columns = Array.from({length: sites}, () => Math.floor(rng() * sites));
      else {
        columns = Array.from({length: sites}, (_, i) => i);
        for (let i = sites - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); [columns[i], columns[j]] = [columns[j], columns[i]]; }
        columns = columns.slice(0, Math.max(1, Math.floor(sites * fraction))).sort((a, b) => a - b);
      }
      results.push(records.map(r => ({name: r.name, sequence: columns.map(i => r.sequence[i]).join('')})));
    }
    return results;
  }
  let extraRunner = null;
  function registerRunner(runner) { extraRunner = runner; }
  function runTask(task) {
    if (!task || typeof task !== 'object') fail('Expected an analysis task.');
    const {program, input, options = {}} = task;
    checkText(input);
    switch (program) {
      case 'buildtree': {
        const result = analyze(input, options.model || 'p', options.method || 'upgma');
        return {...result, files: {'tree.nwk': writeNewick(result.tree) + '\n'}, summary: 'Browser tree analysis complete.'};
      }
      case 'dnadist': case 'protdist': {
        const protein = program === 'protdist', model = options.model || (protein ? 'poisson' : 'jc');
        if (!(protein ? ['protein-p', 'poisson'] : ['p', 'jc', 'k2p']).includes(model)) fail('Model does not match the selected program.');
        const records = parseAlignment(input, protein ? 'protein' : 'dna'), matrix = distanceMatrix(records, model);
        return {files: {'distances.txt': formatMatrix(records.map(r => r.name), matrix)}, summary: `${records.length} taxa · ${records[0].sequence.length} sites · ${model}`};
      }
      case 'neighbor': {
        const {names, matrix} = parseMatrix(input), method = options.method || 'nj';
        if (!['nj', 'upgma'].includes(method)) fail('Unknown tree method.');
        const tree = method === 'nj' ? neighborJoining(names, matrix) : upgma(names, matrix);
        tree.units = 'input distance units';
        return {files: {'tree.nwk': writeNewick(tree) + '\n'}, tree, summary: `${names.length} taxa · ${method === 'nj' ? 'Neighbor joining (unrooted; display root arbitrary)' : 'UPGMA (molecular-clock assumption)'}. Negative NJ limbs, if any, are preserved.`};
      }
      case 'seqboot': {
        const records = parseAlignment(input, options.alphabet || 'dna'), datasets = resample(records, options);
        return {files: {'replicates.fasta': datasets.map((r, i) => `; Replicate ${i + 1}\n${fasta(r)}`).join('\n')}, summary: `${datasets.length} ${options.mode || 'bootstrap'} datasets · seed ${options.seed ?? 1}. Alignment resampling only; not branch support.`};
      }
      case 'consense': {
        const trees = parseNewick(input), tree = consensus(trees, options.mode || 'majority');
        return {files: {'consensus.nwk': writeNewick(tree) + '\n'}, tree, summary: `${trees.length} trees · rooted ${options.mode || 'majority'} consensus. Input rooting matters; internal labels are clade frequencies (%), not inferred confidence.`};
      }
      case 'treedist': {
        const trees = parseNewick(input);
        if (trees.length < 2) fail('Tree distances require at least two Newick trees.');
        if (trees.length > 100) fail('Tree distance comparison supports at most 100 trees.');
        sameTaxa(trees);
        const rooted = options.rooted === true;
        const matrix = trees.map(a => trees.map(b => robinsonFoulds(a, b, !rooted)));
        return {files: {'tree-distances.txt': formatMatrix(trees.map((_, i) => `tree_${i + 1}`), matrix)}, summary: `${trees.length} trees · ${rooted ? 'rooted clade' : 'unrooted split'} Robinson–Foulds distance (unnormalized). Branch lengths ignored.`};
      }
      default: if (extraRunner) return extraRunner(task);
        fail('This PHYLIP program has not been implemented in JavaScript.');
    }
  }
  return {parseFasta, parsePhylip, parseAlignment, validateRecords, fasta, distance, distanceMatrix, validateMatrix, parseMatrix, formatMatrix, upgma, neighborJoining, analyze, newick: writeNewick, parseNewick, leafNames, clades, robinsonFoulds, consensus, random, resample, registerRunner, runTask};
});
