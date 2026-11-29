const example = `>Human
ATGCTAGCTAGCTACGATCGATCGTACGATCG
>Chimpanzee
ATGCTAGCTAGCTACGATCGATCGTACGATCA
>Gorilla
ATGCTAGCTAGCTACGATCGATCATACGATCA
>Orangutan
ATGCTAGCTAGCTACGATCAATCATACGATCA
>Gibbon
ATGCTAGCTAGTTACGATCAATCATACGATCA`;
const $ = id => document.getElementById(id);
let result = null, treeWorker = null, treeTimer = null;
$('sequences').value = example;
function stopTree() {
  if (treeWorker) treeWorker.terminate(); treeWorker = null; clearTimeout(treeTimer);
  $('run').disabled = false; $('run').textContent = 'Build phylogenetic tree ↗';
}
function updateStatus() {
  stopTree();
  const text = $('sequences').value;
  const count = (text.match(/^>/gm) || []).length;
  $('inputStatus').textContent = count ? `${count} sequences in editor` : text.trim() ? 'Alignment ready to validate' : 'Ready for your sequences';
  if (result) {
    result = null; $('download').disabled = true;
    const empty = document.createElement('div'); empty.className = 'empty'; empty.textContent = 'Input changed. Build a fresh tree to update the results.'; $('treeArea').replaceChildren(empty);
    ['statSeq', 'statSites', 'statMethod'].forEach(id => $(id).textContent = '—');
  }
}
$('sequences').addEventListener('input', updateStatus);
for (const id of ['model', 'method']) $(id).addEventListener('change', updateStatus);
$('loadExample').addEventListener('click', () => { $('sequences').value = example; $('error').textContent = ''; updateStatus(); });
$('file').addEventListener('change', async event => {
  const file = event.target.files[0]; if (!file) return;
  try {
    if (file.size > 2 * 1024 * 1024) throw new Error('Upload exceeds 2 MiB.');
    $('sequences').value = await file.text(); $('error').textContent = ''; updateStatus();
  } catch (error) { $('error').textContent = error.message || 'Could not read that file.'; }
  event.target.value = '';
});
function drawTree(tree, count, target = $('treeArea')) {
  const ns = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(ns, 'svg');
  const width = 700, height = Math.max(300, count * 34 + 50), left = 35, right = 440;
  svg.setAttribute('viewBox', `0 0 ${width} ${height}`); svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', tree.unrooted ? 'Unrooted neighbor-joining tree; display root is arbitrary' : 'Phylogenetic tree');
  svg.style.minHeight = height + 'px';
  const positions = new Map(); let leaf = 0;
  const metric = tree.height !== undefined || tree.children?.some(n => n.length !== undefined);
  // A separate walk avoids conflating UPGMA heights with NJ branch lengths.
  function locate(node, distance) {
    const p = {distance, y: 0}; positions.set(node, p);
    if (!node.children) p.y = 25 + leaf++ * (height - 50) / Math.max(count - 1, 1);
    else {
      node.children.forEach(child => locate(child, distance + (child.length !== undefined ? child.length : node.height !== undefined ? node.height - child.height : 1)));
      p.y = node.children.reduce((sum, child) => sum + positions.get(child).y, 0) / node.children.length;
    }
  }
  locate(tree, 0);
  const distances = [...positions.values()].map(p => p.distance), min = Math.min(0, ...distances), max = Math.max(...distances);
  const x = node => max > min ? left + (positions.get(node).distance - min) / (max - min) * (right - left) : left;
  function element(tag, attrs, text) {
    const element = document.createElementNS(ns, tag); for (const [key, value] of Object.entries(attrs)) element.setAttribute(key, value);
    if (text !== undefined) element.textContent = text; svg.appendChild(element); return element;
  }
  function draw(node) {
    const p = positions.get(node), xx = x(node);
    if (!node.children) {
      element('circle', {cx: xx, cy: p.y, r: 4, fill: '#699b70'});
      const label = element('text', {x: xx + 10, y: p.y + 4, fill: '#456c50', 'font-size': 12, 'font-family': 'sans-serif'}, node.name.length > 28 ? node.name.slice(0, 27) + '…' : node.name);
      const title = document.createElementNS(ns, 'title'); title.textContent = node.name; label.appendChild(title);
    } else {
      const ys = node.children.map(c => positions.get(c).y);
      element('line', {x1: xx, y1: Math.min(...ys), x2: xx, y2: Math.max(...ys), stroke: '#86a98a', 'stroke-width': 1.7});
      for (const child of node.children) { const yy = positions.get(child).y; element('line', {x1: xx, y1: yy, x2: x(child), y2: yy, stroke: '#86a98a', 'stroke-width': 1.7}); draw(child); }
      element('circle', {cx: xx, cy: p.y, r: 3, fill: '#b7cdb0'});
      if (node.support !== undefined) element('text', {x: xx + 5, y: p.y - 7, fill: '#52735b', 'font-size': 10}, node.support + '%');
    }
  }
  draw(tree);
  if (metric && max > min) {
    const distance = (max - min) / 5, length = (right - left) / 5;
    element('line', {x1: left, x2: left + length, y1: height - 10, y2: height - 10, stroke: '#52735b'});
    element('text', {x: left + length + 7, y: height - 6, fill: '#52735b', 'font-size': 10}, distance.toPrecision(3) + ' ' + (tree.units || 'substitutions/site'));
  }
  target.replaceChildren(svg);
}
function acceptTree(next) {
  result = next; drawTree(next.tree, next.records.length);
  $('statSeq').textContent = next.records.length; $('statSites').textContent = next.sites;
  $('statMethod').textContent = next.method === 'nj' ? 'NJ · unrooted' : 'UPGMA';
  $('download').disabled = false; $('error').textContent = '';
}
$('run').addEventListener('click', () => {
  updateStatus(); $('error').textContent = '';
  const task = {program: 'buildtree', input: $('sequences').value, options: {model: $('model').value, method: $('method').value}};
  if (location.protocol === 'file:' || typeof Worker === 'undefined') {
    try {
      if (task.input.length > 20000) throw new Error('Open the hosted site for larger worker-based analyses.');
      acceptTree(Phylo.runTask(task));
    } catch (error) { $('error').textContent = error.message; }
    return;
  }
  try {
    treeWorker = new Worker('worker.js'); $('run').disabled = true; $('run').textContent = 'Building on your device…';
    treeWorker.onmessage = ({data}) => { stopTree(); if (data.ok) acceptTree(data.result); else $('error').textContent = data.error; };
    treeWorker.onerror = () => { stopTree(); $('error').textContent = 'Browser worker failed to load. Reload from a compatible static host.'; };
    treeTimer = setTimeout(() => { stopTree(); $('error').textContent = 'Analysis stopped after 60 seconds. Try fewer taxa or sites.'; }, 60000);
    treeWorker.postMessage(task);
  } catch (_) { stopTree(); $('error').textContent = 'Browser workers are unavailable on this host.'; }
});
$('download').addEventListener('click', () => {
  if (!result) return;
  const url = URL.createObjectURL(new Blob([Phylo.newick(result.tree) + '\n'], {type: 'text/plain'}));
  const a = document.createElement('a'); a.href = url; a.download = 'phoenix-tree.nwk'; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
});
updateStatus();
