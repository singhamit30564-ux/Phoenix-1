/* Browser-only workflows. No fetch, server, native executables or telemetry. */
(function () {
  'use strict';
  const el = id => document.getElementById(id);
  const dna = '>Human\nACGTACGTACGT\n>Chimpanzee\nACGTACGTACGA\n>Gorilla\nACGTACGTTCGA\n>Gibbon\nACGTTCGTTCGA\n';
  const configurations = {
    dnadist: {scope: 'DNA distances: p-distance, Jukes–Cantor or Kimura 2-parameter. Pairwise deletion of N, ?, -; undefined corrections are rejected. Not PHYLIP’s full dnadist model set. Export names must not contain whitespace.', label: 'ALIGNED DNA · FASTA / SEQUENTIAL PHYLIP', example: dna,
      options: [{key: 'model', label: 'DISTANCE MODEL', values: [['jc', 'Jukes–Cantor'], ['p', 'p-distance'], ['k2p', 'Kimura 2-parameter']]}]},
    protdist: {scope: 'Protein p-distance and Poisson correction only—not JTT, WAG, PAM or PHYLIP’s empirical models. Standard 20 amino acids; X, B, Z, J, ?, - are excluded pairwise. Export names must not contain whitespace.', label: 'ALIGNED PROTEINS · FASTA / SEQUENTIAL PHYLIP', example: '>Human\nACDEFGHIKLMNPQRSTVWY\n>Chimpanzee\nACDEFGHIKLMNPQRSTVWF\n>Gorilla\nACDEFGHIKLMNPQRATVWF\n',
      options: [{key: 'model', label: 'DISTANCE MODEL', values: [['poisson', 'Poisson'], ['protein-p', 'p-distance']]}]},
    neighbor: {scope: 'Neighbor joining or size-weighted UPGMA from a full square matrix. NJ is unrooted; its display root is arbitrary. Negative NJ branch lengths are retained, not silently clipped. UPGMA assumes a molecular clock. Matrix names must not contain spaces.', label: 'FULL SQUARE DISTANCE MATRIX', example: '5\nA 0 5 9 9 8\nB 5 0 10 10 9\nC 9 10 0 8 7\nD 9 10 8 0 3\nE 8 9 7 3 0\n',
      options: [{key: 'method', label: 'TREE METHOD', values: [['nj', 'Neighbor joining'], ['upgma', 'UPGMA']]}]},
    seqboot: {scope: 'Alignment-column bootstrap or delete-fraction jackknife, with a reproducible xorshift32 seed. Produces datasets only, not branch support. No permutation or gene-frequency resampling. Download contains FASTA blocks separated by “; Replicate” comments; split blocks before reuse.', label: 'ALIGNED DNA / PROTEINS', example: dna,
      options: [{key: 'alphabet', label: 'DATA TYPE', values: [['dna', 'DNA'], ['protein', 'Protein']]}, {key: 'mode', label: 'RESAMPLING', values: [['bootstrap', 'Bootstrap'], ['jackknife', 'Jackknife']]}, {key: 'replicates', label: 'REPLICATES (1–1000)', type: 'number', value: 100, min: 1, max: 1000}, {key: 'seed', label: 'SEED (1–4294967295)', type: 'number', value: 42, min: 1, max: 4294967295}, {key: 'fraction', label: 'JACKKNIFE RETAINED FRACTION', type: 'number', value: .5, min: .01, max: 1, step: .01}]},
    consense: {scope: 'Rooted strict or majority-rule (>50%) clade consensus. All trees must share taxa and a meaningful common rooting. Internal labels report clade frequencies (%). No unrooted or extended-majority consensus; no branch-length averaging. Treating unrooted input as rooted can change the result.', label: 'NEWICK TREES · SAME TAXA / ROOTING', example: '((A,B),(C,D));\n((A,B),(C,D));\n((A,C),(B,D));\n',
      options: [{key: 'mode', label: 'ROOTED CONSENSUS', values: [['majority', 'Majority rule (>50%)'], ['strict', 'Strict (100%)']]}]},
    treedist: {scope: 'Unnormalized Robinson–Foulds symmetric difference: unrooted splits or rooted clades. Branch lengths are ignored. Same taxon set required; unresolved trees are supported. This is not branch-score distance.', label: 'NEWICK TREES · SAME TAXA', example: '((A,B),(C,D));\n((A,C),(B,D));\n(A,B,(C,D));\n',
      options: [{key: 'rooted', label: 'COMPARISON', values: [['false', 'Unrooted splits'], ['true', 'Rooted clades']]}]}
  };
  Object.assign(configurations, PhyloWorkflowExtras);
  const programs = PhyloPrograms;
  let selected, worker = null, busy = false, timer = null;
  const drafts = new Map();
  function options() {
    return Object.fromEntries([...el('labOptions').querySelectorAll('input,select')].map(field => [field.dataset.key, field.type === 'number' ? Number(field.value) : field.dataset.key === 'rooted' ? field.value === 'true' : field.value]));
  }
  function clearResults() { el('labOutputs').replaceChildren(); el('labError').textContent = ''; el('labStatus').textContent = ''; }
  function cancel(message = 'Analysis cancelled. No results were kept.') {
    if (worker) worker.terminate(); worker = null; clearTimeout(timer); busy = false;
    el('labCancel').hidden = true; el('labRun').disabled = !selected?.implemented;
    if (message) el('labStatus').textContent = message;
  }
  function invalidate() { if (busy) cancel('Input changed; previous analysis cancelled.'); clearResults(); }
  function saveDraft() { if (selected?.implemented) drafts.set(selected.id, {input: el('labInput').value, options: options()}); }
  function render() {
    const query = el('programSearch').value.toLowerCase(), category = el('programCategory').value;
    const matches = programs.filter(p => (!el('availableOnly').checked || p.implemented) && `${p.id} ${p.category} ${p.description}`.toLowerCase().includes(query) && (!category || p.category === category));
    const nodes = matches.map(p => {
      const button = document.createElement('button'); button.className = 'program-item' + (selected === p ? ' selected' : ''); button.setAttribute('aria-pressed', String(selected === p));
      const title = document.createElement('strong'); title.textContent = p.id;
      const tag = document.createElement('small'); tag.textContent = p.implemented ? 'JS SUBSET' : 'NOT IMPLEMENTED';
      const description = document.createElement('span'); description.textContent = p.description;
      button.append(title, tag, description); button.addEventListener('click', () => select(p)); return button;
    });
    if (!nodes.length) { const p = document.createElement('p'); p.textContent = 'No matching workflows.'; nodes.push(p); }
    el('programList').replaceChildren(...nodes);
  }
  function select(program) {
    saveDraft(); cancel(''); selected = program; clearResults();
    const config = configurations[program.id];
    el('programTitle').textContent = program.id;
    el('programDescription').textContent = program.description;
    el('availability').textContent = config ? 'JS SUBSET' : 'NOT IMPLEMENTED';
    el('workflowScope').textContent = config?.scope || 'This program is on the roadmap, not available. There is no substitute algorithm behind this entry. See the capability table in README.md for current coverage.';
    el('labRun').disabled = !config; el('labInput').disabled = !config; el('labExample').disabled = !config; el('labUpload').disabled = !config;
    el('labInputLabel').textContent = config?.label || 'NOT YET AVAILABLE';
    const draft = drafts.get(program.id);
    el('labInput').value = draft?.input ?? config?.example ?? '';
    el('labOptions').replaceChildren();
    for (const option of config?.options || []) {
      const div = document.createElement('div'), label = document.createElement('label');
      label.htmlFor = 'option-' + option.key; label.textContent = option.label;
      const field = document.createElement(option.values ? 'select' : 'input'); field.id = label.htmlFor; field.dataset.key = option.key;
      if (option.values) for (const [value, text] of option.values) { const opt = document.createElement('option'); opt.value = value; opt.textContent = text; field.append(opt); }
      else { field.type = option.type; if (option.type === 'number') { field.min = option.min; field.max = option.max; field.step = option.step || 1; } field.value = option.value; }
      if (draft && option.key in draft.options) field.value = String(draft.options[option.key]);
      field.addEventListener('input', invalidate); div.append(label, field); el('labOptions').append(div);
    }
    render();
  }
  function showOutput(result) {
    el('labStatus').textContent = result.summary;
    for (const [name, text] of Object.entries(result.files)) {
      const details = document.createElement('details'); details.open = true;
      const summary = document.createElement('summary'); summary.textContent = name;
      const pre = document.createElement('pre'); pre.textContent = text.length > 50000 ? text.slice(0, 50000) + '\n… Preview truncated. Download contains the complete result.' : text;
      const button = document.createElement('button'); button.className = 'download'; button.textContent = '↓ Download ' + name;
      button.addEventListener('click', () => {
        const url = URL.createObjectURL(new Blob([text], {type: 'text/plain'})), a = document.createElement('a'); a.href = url; a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
      });
      details.append(summary, button, pre); el('labOutputs').append(details);
      if (name.endsWith('.svg')) { const image = document.createElement('img'); image.className = 'plot-preview'; image.alt = 'Exported topology diagram'; image.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(text); el('labOutputs').prepend(image); }
    }
    if (result.tree && !result.files['tree.svg'] && typeof drawTree === 'function') {
      const area = document.createElement('div'); area.className = 'tree-area'; el('labOutputs').prepend(area);
      drawTree(result.tree, Phylo.leafNames(result.tree).length, area);
    }
  }
  el('labRun').addEventListener('click', () => {
    if (!selected?.implemented || busy) return;
    clearResults();
    const invalid = [...el('labOptions').querySelectorAll('input')].find(field => field.type === 'number' && (!field.value || !field.checkValidity()));
    if (invalid) { invalid.reportValidity(); el('labError').textContent = 'Check the numeric option bounds.'; return; }
    const task = {program: selected.id, input: el('labInput').value, options: options()};
    if (location.protocol === 'file:' || typeof Worker === 'undefined') {
      // Direct-file browsers commonly block workers. Small synchronous fallback is explicit.
      const searchPrograms = new Set(['dnapars','dnapenny','dnacomp','pars','mix','penny','dollop','dolpenny','protpars','dnaml','dnamlk','proml','promlk','fitch','kitsch','contml','restml']);
      const taxa = (task.input.match(/^>/gm) || []).length || Number(task.input.trim().match(/^(\d+)\s/)?.[1] || 0);
      const expensiveSearch = searchPrograms.has(task.program) && (taxa > 4 || task.input.length > 500);
      const expensiveClique = task.program === 'clique' && Math.max(0, ...task.input.split(/\r?\n/).filter(line => !line.startsWith('>')).map(line => line.trim().length)) > 12;
      if (task.input.length > 20000 || task.options.replicates > 100 || expensiveSearch || expensiveClique || (task.program === 'treedist' && (task.input.match(/;/g) || []).length > 10)) { el('labError').textContent = 'For larger analyses, open the hosted site so cancellable browser workers are available.'; return; }
      try { showOutput(Phylo.runTask(task)); } catch (error) { el('labError').textContent = error.message; }
      return;
    }
    try {
      worker = new Worker('worker.js'); busy = true; el('labRun').disabled = true; el('labCancel').hidden = false;
      el('labStatus').textContent = 'Working on your device…';
      worker.onmessage = ({data}) => { cancel(''); if (data.ok) showOutput(data.result); else { el('labStatus').textContent = ''; el('labError').textContent = data.error; } };
      worker.onerror = () => { cancel(''); el('labStatus').textContent = ''; el('labError').textContent = 'Browser worker could not start. Reload the page or try a static host that permits workers.'; };
      timer = setTimeout(() => { cancel('Analysis stopped after 60 seconds.'); }, 60000);
      worker.postMessage(task);
    } catch (_) { cancel(''); el('labError').textContent = 'Browser workers are unavailable. Open the page directly for small analyses, or use a compatible static host.'; }
  });
  el('labCancel').addEventListener('click', () => cancel());
  el('labInput').addEventListener('input', invalidate);
  el('labExample').addEventListener('click', () => { invalidate(); el('labInput').value = configurations[selected.id].example; });
  el('labUpload').addEventListener('change', async event => {
    const file = event.target.files[0]; if (!file) return;
    const program = selected;
    invalidate();
    try { if (file.size > 2 * 1024 * 1024) throw new Error('Upload exceeds 2 MiB.'); const text = await file.text(); if (selected === program) el('labInput').value = text; }
    catch (error) { el('labError').textContent = error.message; }
    event.target.value = '';
  });
  for (const category of [...new Set(programs.map(p => p.category))]) { const option = document.createElement('option'); option.value = category; option.textContent = category; el('programCategory').append(option); }
  for (const id of ['programSearch', 'programCategory', 'availableOnly']) el(id).addEventListener(id === 'programSearch' ? 'input' : 'change', render);
  el('workerNotice').textContent = location.protocol === 'file:' ? 'Direct-file mode: small analyses run on the page; larger jobs need a static-hosted page for cancellable browser workers. No backend is needed.' : 'Analyses run in a cancellable browser worker. No backend, native program or sequence upload.';
  select(programs.find(p => p.id === 'dnadist'));
})();
