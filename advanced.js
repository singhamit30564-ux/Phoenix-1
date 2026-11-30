/* Independent bounded-search and trait algorithms. See per-workflow scope. */
(function (root, factory) {
  const core = typeof module === 'object' && module.exports ? require('./analysis') : root.Phylo;
  const api = factory(core);
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.PhyloAdvanced = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function (P) {
  'use strict';
  const fail = message => { throw new Error(message); };
  const clone = value => JSON.parse(JSON.stringify(value));
  function textInput(text) {
    if (typeof text !== 'string' || !text.trim()) fail('Provide nonempty text input.');
    if (text.length > 2 * 1024 * 1024) fail('Input exceeds 2 MiB.');
  }
  function boundedInteger(value, min, max, label) {
    if (!Number.isInteger(value) || value < min || value > max) fail(`${label} must be an integer from ${min} to ${max}.`);
    return value;
  }
  function parseTraits(text, binary = false) {
    textInput(text);
    const records = []; let current;
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim(); if (!line) continue;
      if (line.startsWith('>')) { current = {name: line.slice(1).trim(), sequence: ''}; records.push(current); }
      else { if (!current) fail('Traits use FASTA-style >taxon headers.'); current.sequence += line.replace(/\s/g, ''); }
    }
    if (records.length < 2 || records.length > 100) fail('Provide 2–100 taxa.');
    if (records.some(r => !r.name) || new Set(records.map(r => r.name)).size !== records.length) fail('Taxon names must be nonempty and unique.');
    if (!records[0].sequence.length || records[0].sequence.length > 5000 || records.some(r => r.sequence.length !== records[0].sequence.length)) fail('Traits must have equal, nonzero lengths of at most 5000 characters.');
    const pattern = binary ? /[^01?\-]/ : /[^0-9?\-]/;
    if (records.some(r => pattern.test(r.sequence))) fail(binary ? 'Binary traits accept 0, 1, ?, - only.' : 'Discrete traits accept states 0–9, ?, - only.');
    return records;
  }
  function parseTable(text, {frequencies = false} = {}) {
    textInput(text);
    const lines = text.trim().split(/\r?\n/).filter(l => l.trim());
    const header = lines.shift().trim().match(/^(\d+)\s+(\d+)$/);
    if (!header) fail('Table header must be: taxa columns. Each following row is name value value…');
    const n = +header[1], m = +header[2];
    if (n < 2 || n > 100 || m < 1 || m > 1000 || lines.length !== n) fail('Table dimensions must be 2–100 taxa, 1–1000 columns, with one row per taxon.');
    const names = [], values = [];
    for (const line of lines) {
      const row = line.trim().split(/\s+/); names.push(row.shift());
      if (row.length !== m || row.some(v => !/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(v) || !Number.isFinite(+v))) fail('Table rows need the declared number of finite numeric values.');
      const numbers = row.map(Number);
      if(numbers.some(v=>Math.abs(v)>1e100))fail('Numeric values exceed the safe computation range; rescale to absolute values ≤1e100.');
      if (frequencies && (numbers.some(v => v < 0 || v > 1) || Math.abs(numbers.reduce((a,b) => a+b,0)-1) > 1e-8)) fail('Allele frequencies must be in [0,1] and each row must sum to one (one locus).');
      values.push(numbers);
    }
    if (new Set(names).size !== n) fail('Table taxon names must be unique.');
    return {names, values};
  }
  function nodePaths(tree, path = []) {
    return [path, ...(tree.children || []).flatMap((c, i) => nodePaths(c, [...path, i]))];
  }
  function at(tree, path) { return path.reduce((n, i) => n.children[i], tree); }
  function insert(tree, path, name) {
    const next = clone(tree), node = {children: [clone(at(next, path)), {name}]};
    if (!path.length) return node;
    at(next, path.slice(0, -1)).children[path.at(-1)] = node; return next;
  }
  function *rootedTopologies(names) {
    if (names.length === 1) { yield {name: names[0]}; return; }
    for (const tree of rootedTopologies(names.slice(0,-1))) for (const path of nodePaths(tree)) yield insert(tree, path, names.at(-1));
  }
  function *topologies(names, rooted = false) {
    if(!Array.isArray(names)||names.length<2||new Set(names).size!==names.length)fail('Topology enumeration needs at least two unique taxa.');
    if (rooted) yield* rootedTopologies(names);
    else for (const rest of rootedTopologies(names.slice(1))) yield {children: [{name: names[0]}, rest]};
  }
  function rootedNniNeighbors(tree) {
    const results = [];
    for (const path of nodePaths(tree)) {
      const node = at(tree, path);
      if (!node.children || node.children.length !== 2) continue;
      for (let side = 0; side < 2; side++) {
        const child = node.children[side];
        if (!child.children || child.children.length !== 2) continue;
        for (let grand = 0; grand < 2; grand++) {
          const next = clone(tree), parent = at(next, path), internal = parent.children[side];
          [internal.children[grand], parent.children[1-side]] = [parent.children[1-side], internal.children[grand]];
          results.push(next);
        }
      }
    }
    return results;
  }
  function nniNeighbors(tree, {rooted = false} = {}) {
    // Root-sensitive Dollo/irreversible models retain the biological root.
    // For reversible scoring, suppress the degree-two display root first:
    // otherwise quartet swaps merely reroot the same unrooted split.
    const topologyOnly = node => node.children ? {children:node.children.map(topologyOnly)} : {name:node.name};
    const clean = topologyOnly(tree);
    if (rooted) return rootedNniNeighbors(clean);
    const graph = new Map();
    function connect(a,b) { graph.get(a).add(b); graph.get(b).add(a); }
    function visit(node) {
      graph.set(node,new Set());
      for (const child of node.children || []) { visit(child); connect(node,child); }
    }
    visit(clean);
    if (graph.get(clean).size === 2) {
      const [a,b] = [...graph.get(clean)];
      graph.get(a).delete(clean); graph.get(b).delete(clean); graph.delete(clean); connect(a,b);
    }
    const leaf = [...graph.keys()].find(n => !n.children);
    function orient(node,from,adjacency) {
      const children = [...adjacency.get(node)].filter(n => n !== from).map(n => orient(n,node,adjacency));
      return children.length ? {children} : {name:node.name};
    }
    const output = [], seen = new Set(), nodes = [...graph.keys()];
    const original = JSON.stringify([...P.clades(clean,true)].sort());
    for (const a of nodes) for (const b of graph.get(a)) {
      if (nodes.indexOf(a) >= nodes.indexOf(b) || graph.get(a).size !== 3 || graph.get(b).size !== 3) continue;
      const x = [...graph.get(a)].find(n => n !== b);
      for (const y of [...graph.get(b)].filter(n => n !== a)) {
        const next = new Map([...graph].map(([node,neighbors]) => [node,new Set(neighbors)]));
        next.get(a).delete(x); next.get(x).delete(a); next.get(b).delete(y); next.get(y).delete(b);
        next.get(a).add(y); next.get(y).add(a); next.get(b).add(x); next.get(x).add(b);
        const neighbor = [...next.get(leaf)][0];
        const candidate = {children:[{name:leaf.name},orient(neighbor,leaf,next)],unrooted:true};
        const key = JSON.stringify([...P.clades(candidate,true)].sort());
        if (key !== original && !seen.has(key)) { seen.add(key); output.push(candidate); }
      }
    }
    return output;
  }
  function requireTaxa(tree, records) {
    const left = P.leafNames(tree).sort(), right = records.map(r => r.name).sort();
    if (JSON.stringify(left) !== JSON.stringify(right)) fail('Tree and data must contain exactly the same unique taxa.');
  }
  const aminoAcids='ACDEFGHIKLMNPQRSTVWY';
  const geneticStates=[...aminoAcids].flatMap(aa=>aa==='S'?['S_TC','S_AG']:[aa]);
  function proteinCosts() {
    const bases='TCAG', code='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',codons=[];
    let index=0;for(const a of bases)for(const b of bases)for(const c of bases){const aa=code[index++];if(aa!=='*')codons.push({dna:a+b+c,aa:aa==='S'?(a==='T'?'S_TC':'S_AG'):aa});}
    const matrix=geneticStates.map((a,i)=>geneticStates.map((b,j)=>i===j?0:Infinity));
    for(const a of codons)for(const b of codons)if([...a.dna].filter((c,i)=>c!==b.dna[i]).length===1)matrix[geneticStates.indexOf(a.aa)][geneticStates.indexOf(b.aa)]=a.aa===b.aa?0:1;
    for(let k=0;k<geneticStates.length;k++)for(let i=0;i<geneticStates.length;i++)for(let j=0;j<geneticStates.length;j++)matrix[i][j]=Math.min(matrix[i][j],matrix[i][k]+matrix[k][j]);
    return matrix;
  }
  const geneticCosts=proteinCosts();
  // Sankoff dynamic programming: unordered, ordered, or irreversible binary changes.
  function parsimonyScore(tree, records, {alphabet = 'dna', model = 'unordered'} = {}) {
    requireTaxa(tree, records);
    if (!['unordered','ordered','irreversible','dollo','genetic'].includes(model)) fail('Unknown parsimony model.');
    const source = alphabet === 'dna' ? 'ACGT' : alphabet === 'protein' ? 'ACDEFGHIKLMNPQRSTVWY' : model === 'irreversible' || model === 'dollo' ? '01' : '0123456789';
    if (!['dna','protein','traits'].includes(alphabet)) fail('Unknown parsimony alphabet.');
    if (['irreversible','dollo'].includes(model) && records.some(r => /[^01?\-]/.test(r.sequence))) fail('This model requires binary traits.');
    const lookup = new Map(records.map(r => [r.name,r.sequence]));
    let total = 0; const siteScores = [];
    for (let site = 0; site < records[0].sequence.length; site++) {
      const observed = [...new Set(records.map(r => r.sequence[site]).filter(c => source.includes(c)))];
      const states = model === 'genetic' ? geneticStates : model === 'ordered' ? source.slice(0, Math.max(0,...observed.map(Number))+1).split('') : model === 'dollo' || model === 'irreversible' ? ['0','1'] : observed;
      if (states.length <= 1 && model !== 'dollo' && model !== 'irreversible') { siteScores.push(0); continue; }
      if (model === 'dollo') {
        // DP indexed by state and total 0->1 gains (0 or 1). Virtual ancestor is 0.
        function visit(node) {
          if (!node.children) {
            const char = lookup.get(node.name)[site];
            return [0,1].map(s => [char === '?' || char === '-' || +char === s ? 0 : Infinity, Infinity]);
          }
          const children = node.children.map(visit), result = [[Infinity,Infinity],[Infinity,Infinity]];
          for (let s = 0; s < 2; s++) {
            let acc = [0,Infinity];
            for (const child of children) {
              const next = [Infinity,Infinity];
              for (let used = 0; used < 2; used++) for (let c = 0; c < 2; c++) for (let gains = 0; gains < 2; gains++) {
                const g = used + gains + (s === 0 && c === 1 ? 1 : 0);
                if (g < 2) next[g] = Math.min(next[g],acc[used]+child[c][gains]+(s !== c ? 1 : 0));
              }
              acc = next;
            }
            result[s] = acc;
          }
          return result;
        }
        const root = visit(tree), score = Math.min(root[0][0],root[0][1],root[1][0]+1);
        siteScores.push(score); total += score; continue;
      }
      function visit(node) {
        if (!node.children) { const char = lookup.get(node.name)[site]; return states.map(s => !source.includes(char) || s === char || (model === 'genetic' && char === 'S' && s.startsWith('S_')) ? 0 : Infinity); }
        const childCosts = node.children.map(visit);
        return states.map(s => childCosts.reduce((sum,costs) => sum + Math.min(...states.map((t,j) => costs[j] + (model === 'irreversible' && s === '1' && t === '0' ? Infinity : model === 'genetic' ? geneticCosts[geneticStates.indexOf(s)][geneticStates.indexOf(t)] : model === 'ordered' ? Math.abs(+s - +t) : s === t ? 0 : 1))),0));
      }
      const root = visit(tree);
      const score = model === 'irreversible' ? Math.min(root[0],root[1]+1) : Math.min(...root);
      siteScores.push(score); total += score;
    }
    return {score:total, siteScores};
  }
  function parsimonySearch(records, {alphabet = 'dna', model = 'unordered', exact = true, objective = 'steps'} = {}) {
    const rooted = model === 'dollo' || model === 'irreversible';
    if (!['steps','compatible'].includes(objective)) fail('Unknown parsimony objective.');
    const limit = exact ? (rooted ? 6 : 7) : 30;
    if (records.length > limit || records[0].sequence.length > 2000) fail(`${exact ? 'Exact' : 'Heuristic'} search supports at most ${limit} taxa and 2000 sites. Use fewer taxa/sites.`);
    const names = records.map(r => r.name);
    const minima = Array.from({length:records[0].sequence.length},(_,s)=>Math.max(0,new Set(records.map(r=>r.sequence[s]).filter(c=>(alphabet==='dna'?'ACGT':'0123456789').includes(c))).size-1));
    function evaluate(t) { const result=parsimonyScore(t,records,{alphabet,model}); return {...result, value:objective==='compatible' ? result.siteScores.reduce((sum,s,i)=>sum+(s===minima[i]?0:1),0) : result.score}; }
    let best, bestResult, evaluated = 0, tied = 0;
    function consider(t) { const result=evaluate(t); evaluated++; if(!bestResult || result.value<bestResult.value) {best=t;bestResult=result;tied=1;} else if(result.value===bestResult.value)tied++; }
    if (exact) for (const tree of topologies(names,rooted)) consider(tree);
    else {
      best={children:[{name:names[0]},{name:names[1]}]};
      // Use the relevant subset while constructing the tree; fixed taxon order is explicit.
      for (let n=2;n<names.length;n++) {
        const subset=records.slice(0,n+1); let chosen, score=Infinity;
        for(const path of nodePaths(best)) {const candidate=insert(best,path,names[n]);const value=parsimonyScore(candidate,subset,{alphabet,model}).score;evaluated++;if(value<score){chosen=candidate;score=value;}}
        best=chosen;
      }
      bestResult=evaluate(best);tied=1;
      for(let round=0;round<10;round++) {const before=bestResult.value;for(const t of nniNeighbors(best,{rooted})){const r=evaluate(t);evaluated++;if(r.value<bestResult.value){best=t;bestResult=r;}}if(bestResult.value===before)break;}
    }
    const compatible = model === 'unordered' ? bestResult.siteScores.filter((s,i)=>s===minima[i]).length : null;
    const totalSites = records[0].sequence.length;
    const objectiveMetric = objective === 'compatible' ? 'compatibleSites' : 'parsimonyChanges';
    return {tree:best, score:bestResult.score, parsimonyChanges:bestResult.score,
      siteScores:bestResult.siteScores, compatible, totalSites,
      objective:{metric:objectiveMetric, direction:objective === 'compatible' ? 'maximize' : 'minimize',
        value:objective === 'compatible' ? compatible : bestResult.score}, evaluated, tied, exact};
  }
  function geneDistances(table, model = 'nei') {
    if (!['nei','chord','reynolds'].includes(model)) fail('Unknown gene-frequency model.');
    const {names,values} = table;
    const matrix=values.map((p,i)=>values.map((q,j)=>{
      if(i===j)return 0;
      const dot=p.reduce((s,x,k)=>s+x*q[k],0), pp=p.reduce((s,x)=>s+x*x,0), qq=q.reduce((s,x)=>s+x*x,0);
      if(model==='nei'){const identity=dot/Math.sqrt(pp*qq);if(identity<=0)fail('Nei distance is infinite for populations with no shared alleles.');return Math.max(0,-Math.log(Math.min(1,identity)));}
      if(model==='chord')return Math.sqrt(Math.max(0,2*(1-p.reduce((s,x,k)=>s+Math.sqrt(x*q[k]),0))));
      const denominator=2*(1-dot);if(denominator<=0)return 0;
      return Math.sqrt(p.reduce((s,x,k)=>s+(x-q[k])**2,0)/denominator);
    }));
    return {names,matrix};
  }
  function independentContrasts(tree, table) {
    requireTaxa(tree,table.names.map(name=>({name})));
    const data=new Map(table.names.map((name,i)=>[name,table.values[i]])), contrasts=[];
    function visit(node,isRoot=false) {
      if(!isRoot && (!Number.isFinite(node.length)||node.length<=0||node.length>1e100))fail('Contrasts require strictly positive lengths ≤1e100 on every non-root branch; rescale extreme units.');
      if(!node.children)return {values:data.get(node.name),variance:node.length};
      if(node.children.length!==2)fail('Independent contrasts require a rooted bifurcating tree.');
      const [a,b]=node.children.map(c=>visit(c)),sum=a.variance+b.variance;
      const values=a.values.map((x,i)=>b.variance/sum*x+a.variance/sum*b.values[i]);
      contrasts.push(a.values.map((x,i)=>(x-b.values[i])/Math.sqrt(sum)));
      return {values,variance:(node.length||0)+a.variance/sum*b.variance};
    }
    const root=visit(tree,true),columns=table.values[0].length;
    const covariance=Array.from({length:columns},(_,i)=>Array.from({length:columns},(_,j)=>contrasts.reduce((s,c)=>s+c[i]*c[j],0)/contrasts.length));
    return {contrasts,root:root.values,covariance};
  }
  function factorTraits(records) {
    const columns=[];
    for(let site=0;site<records[0].sequence.length;site++) {
      const observed=records.map(r=>r.sequence[site]).filter(c=>/[0-9]/.test(c)).map(Number);
      const max=Math.max(0,...observed);
      for(let threshold=1;threshold<=max;threshold++)columns.push({site,threshold});
    }
    if(!columns.length)fail('No variable ordered states to factor.');
    return {records:records.map(r=>({name:r.name,sequence:columns.map(({site,threshold})=>/[?\-]/.test(r.sequence[site])?'?':+r.sequence[site]>=threshold?'1':'0').join('')})),columns};
  }
  function compatibilityClique(records) {
    const sites=records[0].sequence.length;
    if(sites>32)fail('Exact compatibility clique supports at most 32 binary characters.');
    const compatible=Array.from({length:sites},()=>Array(sites).fill(true));
    for(let i=0;i<sites;i++)for(let j=0;j<i;j++) {
      const pairs=new Set(records.map(r=>r.sequence[i]+r.sequence[j]).filter(s=>/^[01]{2}$/.test(s)));
      compatible[i][j]=compatible[j][i]=pairs.size<4;
    }
    let best=[],visited=0;
    function expand(current,candidates) {
      if(++visited>1000000)fail('Clique search exceeded its one-million-node budget. Reduce character count.');
      if(current.length+candidates.length<=best.length)return;
      if(!candidates.length){if(current.length>best.length)best=current;return;}
      while(candidates.length){if(current.length+candidates.length<=best.length)return;const v=candidates.shift();const next=candidates.filter(w=>compatible[v][w]);if(!next.length&&current.length+1>best.length)best=[...current,v];else expand([...current,v],next);}
    }
    expand([],Array.from({length:sites},(_,i)=>i));
    return {characters:best.map(i=>i+1),compatibility:compatible,visited};
  }
  // Equal-frequency, equal-exchangeability CTMC; k=4 is JC69, k=20 Poisson.
  function logLikelihood(tree, records, alphabet = 'dna') {
    requireTaxa(tree,records);
    if(!['dna','protein'].includes(alphabet))fail('Likelihood alphabet must be DNA or protein.');
    const states=alphabet==='dna'?'ACGT':'ACDEFGHIKLMNPQRSTVWY',k=states.length,lookup=new Map(records.map(r=>[r.name,r.sequence]));
    for(const path of nodePaths(tree).slice(1)){const node=at(tree,path);if(!Number.isFinite(node.length)||node.length<0)fail('Likelihood requires finite nonnegative branch lengths.');}
    let total=0;
    // Repeated patterns are evaluated once.
    const patterns=new Map();
    for(let site=0;site<records[0].sequence.length;site++){const pattern=records.map(r=>r.sequence[site]).join('');const item=patterns.get(pattern);if(item)item.count++;else patterns.set(pattern,{site,count:1});}
    for(const {site,count} of patterns.values()) {
      function visit(node) {
        if(!node.children){const char=lookup.get(node.name)[site];return {v:[...states].map(s=>!states.includes(char)||s===char?1:0),scale:0};}
        const vector=Array(k).fill(1);let scale=0;
        for(const child of node.children){
          const result=visit(child),different=-Math.expm1(-k*child.length/(k-1))/k;
          const e=Math.exp(-k*child.length/(k-1)),sum=result.v.reduce((a,b)=>a+b,0);
          for(let s=0;s<k;s++)vector[s]*=different*sum+e*result.v[s];
          const max=Math.max(...vector);if(max===0)return {v:vector,scale:-Infinity};
          for(let s=0;s<k;s++)vector[s]/=max;
          scale+=result.scale+Math.log(max);
        }
        return {v:vector,scale};
      }
      const root=visit(tree);total+=count*(Math.log(root.v.reduce((a,b)=>a+b,0)/k)+root.scale);
    }
    return total;
  }
  function maximize(fn,low,high,iterations=16) {
    const ratio=(Math.sqrt(5)-1)/2;let c=high-ratio*(high-low),d=low+ratio*(high-low),fc=fn(c),fd=fn(d);
    for(let i=0;i<iterations;i++){if(fc>fd){high=d;d=c;fd=fc;c=high-ratio*(high-low);fc=fn(c);}else{low=c;c=d;fc=fd;d=low+ratio*(high-low);fd=fn(d);}}
    const candidates=[[low,fn(low)],[high,fn(high)],[c,fc],[d,fd]];return candidates.reduce((best,item)=>item[1]>best[1]?item:best);
  }
  function optimizeLikelihood(tree,records,{alphabet='dna',clock=false,rounds=3,scorer}={}) {
    const next=clone(tree),paths=nodePaths(next),internal=paths.filter(p=>at(next,p).children);
    function heights(node){if(!node.children){node.height=0;return 0;}node.height=Math.max(...node.children.map(heights))+.1;return node.height;}
    function lengths(node){if(node.children)for(const child of node.children){child.length=Math.max(0,node.height-child.height);lengths(child);}}
    if(clock){heights(next);lengths(next);}else for(const p of paths.slice(1))at(next,p).length=.1;
    const scoreTree=scorer || (t=>logLikelihood(t,records,alphabet));
    let score=scoreTree(next);
    for(let round=0;round<rounds;round++) {
      const before=score;
      for(const path of clock?internal:paths.slice(1)) {
        const node=at(next,path),old=clock?node.height:node.length;
        const lower=clock?Math.max(...node.children.map(c=>c.height))+1e-8:1e-8;
        const upper=clock&&path.length?at(next,path.slice(0,-1)).height:5;
        if(upper<=lower)continue;
        const evaluate=x=>{if(clock){node.height=x;lengths(next);}else node.length=x;return scoreTree(next);};
        const [value,candidate]=maximize(evaluate,lower,upper);
        if(candidate>=score){if(clock)node.height=value;else node.length=value;score=candidate;}else{if(clock)node.height=old;else node.length=old;}
        if(clock)lengths(next);
      }
      if(score-before<1e-6)break;
    }
    if(!clock)next.unrooted=true;
    return {tree:next,logLikelihood:score};
  }
  function likelihoodSearch(records,{alphabet='dna',clock=false}={}) {
    const limit=clock?4:5;
    if(records.length>limit||records[0].sequence.length>1000)fail(`Likelihood topology search supports at most ${limit} taxa and 1000 sites. It uses bounded numerical optimization, not PHYLIP's optimizer.`);
    let best,evaluated=0;
    for(const tree of topologies(records.map(r=>r.name),clock)){const candidate=optimizeLikelihood(tree,records,{alphabet,clock});evaluated++;if(!best||candidate.logLikelihood>best.logLikelihood)best=candidate;}
    return {...best,evaluated};
  }
  function leastSquaresTree(names,matrix,{clock=false}={}) {
    if(names.length>7)fail('Least-squares topology search supports at most 7 taxa.');
    if(clock&&names.length>5)fail('Clock-constrained least-squares search supports at most 5 taxa.');
    P.validateMatrix(names,matrix);
    let best;
    for(const raw of topologies(names,clock)) {
      const tree=clone(raw),paths=nodePaths(tree).slice(1),nodes=paths.map(p=>at(tree,p));
      nodes.forEach(n=>n.length=.1);
      const leaves=new Map();
      function walk(n,edges){if(!n.children)leaves.set(n.name,edges);else n.children.forEach(c=>walk(c,[...edges,c]));}walk(tree,[]);
      const pairs=[];
      for(let i=0;i<names.length;i++)for(let j=0;j<i;j++){const left=leaves.get(names[i]),right=leaves.get(names[j]),edges=nodes.filter(n=>left.includes(n)!==right.includes(n));pairs.push({target:matrix[i][j],edges});}
      if(clock) {
        function height(n){n.height=n.children?Math.max(...n.children.map(height))+.1:0;return n.height;}height(tree);
        const internals=nodePaths(tree).map(p=>at(tree,p)).filter(n=>n.children);
        function lengths(n){if(n.children)n.children.forEach(c=>{c.length=n.height-c.height;lengths(c);});}lengths(tree);
        function error(){return pairs.reduce((sum,p)=>sum+(p.edges.reduce((s,n)=>s+n.length,0)-p.target)**2,0);}
        for(let round=0;round<12;round++)for(const node of internals){const parent=nodePaths(tree).map(p=>at(tree,p)).find(n=>n.children?.includes(node));const lo=Math.max(...node.children.map(n=>n.height)),hi=parent?parent.height:Math.max(...matrix.flat())+1;if(hi<=lo)continue;const [value]=maximize(x=>{node.height=x;lengths(tree);return -error();},lo,hi,20);node.height=value;lengths(tree);}
      } else {
        // Coordinate descent solves convex nonnegative ordinary least squares per topology.
        for(let round=0;round<100;round++){let change=0;for(const node of nodes){const affected=pairs.filter(p=>p.edges.includes(node));const target=Math.max(0,affected.reduce((s,p)=>s+p.target-p.edges.filter(n=>n!==node).reduce((v,n)=>v+n.length,0),0)/affected.length);change=Math.max(change,Math.abs(target-node.length));node.length=target;}if(change<1e-9)break;}
      }
      const sse=pairs.reduce((sum,p)=>sum+(p.edges.reduce((s,n)=>s+n.length,0)-p.target)**2,0);
      if(!clock)tree.unrooted=true;
      tree.units='input distance units';
      if(!best||sse<best.sse)best={tree,sse};
    }
    return best;
  }
  function brownianLikelihood(tree, table) {
    requireTaxa(tree,table.names.map(name=>({name})));
    const lookup=new Map(table.names.map((name,i)=>[name,table.values[i]]));
    let logL=0;
    function visit(node,root=false) {
      if(!root&&(!Number.isFinite(node.length)||node.length<=0||node.length>1e100))fail('Brownian likelihood requires positive non-root branch lengths ≤1e100; rescale extreme units.');
      if(!node.children)return {mean:lookup.get(node.name),variance:node.length};
      if(node.children.length!==2)fail('Brownian likelihood requires a bifurcating tree.');
      const [a,b]=node.children.map(n=>visit(n)),variance=a.variance+b.variance;
      for(let i=0;i<a.mean.length;i++)logL-=.5*(Math.log(2*Math.PI*variance)+(a.mean[i]-b.mean[i])**2/variance);
      return {mean:a.mean.map((x,i)=>b.variance/variance*x+a.variance/variance*b.mean[i]),variance:(root?0:node.length)+a.variance/variance*b.variance};
    }
    const result=visit(tree,true);
    // Integrate the ancestral mean under flat Lebesgue measure. This contrast
    // likelihood is invariant to root placement, unlike profiling a root density.
    if(!Number.isFinite(logL)||result.mean.some(x=>!Number.isFinite(x)))fail('Brownian calculation exceeded the numeric range; rescale trait values or branch units.');
    return {logLikelihood:logL,ancestralMean:result.mean};
  }
  function continuousSearch(table) {
    if(table.names.length>5||table.values[0].length>20)fail('Continuous likelihood search supports at most 5 taxa and 20 traits.');
    let best,evaluated=0;
    const maxData=Math.max(1,...table.values.flat().map(Math.abs)),upper=Math.min(1e8,100*maxData*maxData);
    for(const raw of topologies(table.names)) {
      const tree=clone(raw),nodes=nodePaths(tree).slice(1).map(p=>at(tree,p));nodes.forEach(n=>n.length=1);
      let score=brownianLikelihood(tree,table).logLikelihood;
      for(let round=0;round<4;round++)for(const node of nodes){const old=node.length;const [value,logL]=maximize(x=>{node.length=Math.exp(x);return brownianLikelihood(tree,table).logLikelihood;},Math.log(1e-6),Math.log(upper),24);if(logL>=score){node.length=Math.exp(value);score=logL;}else node.length=old;}
      tree.unrooted=true;tree.units='Brownian variance units';
      evaluated++;const report=brownianLikelihood(tree,table);if(!best||score>best.logLikelihood)best={tree,...report};
    }
    return {...best,evaluated};
  }
  function restrictionDistances(records, recognitionLength=6) {
    boundedInteger(recognitionLength,1,20,'Recognition length');
    if(records.some(r=>/[^01?\-]/.test(r.sequence)))fail('Restriction sites must be binary.');
    const matrix=records.map((a,i)=>records.map((b,j)=>{if(i===j)return 0;let left=0,right=0,shared=0;for(let s=0;s<a.sequence.length;s++){const x=a.sequence[s],y=b.sequence[s];if(!'01'.includes(x)||!'01'.includes(y))continue;left+=+x;right+=+y;if(x==='1'&&y==='1')shared++;}if(!left||!right||!shared)fail('Restriction distance is undefined without observed and shared present sites.');return Math.max(0,-Math.log(2*shared/(left+right))/recognitionLength);}));
    return {names:records.map(r=>r.name),matrix};
  }
  function quartetInvariants(records) {
    if(records.length!==4)fail('JC69 quartet invariants require exactly four aligned DNA taxa.');
    // Complete-case columns keep all pairwise moments on the same sample.
    const columns=Array.from({length:records[0].sequence.length},(_,i)=>i).filter(i=>records.every(r=>'ACGT'.includes(r.sequence[i])));
    if(!columns.length)fail('No complete DNA columns for quartet invariants.');
    const f=records.map(a=>records.map(b=>1-4/3*columns.filter(i=>a.sequence[i]!==b.sequence[i]).length/columns.length));
    const splits=[[0,1,2,3],[0,2,1,3],[0,3,1,2]].map(([a,b,c,d])=>({split:`${records[a].name},${records[b].name} | ${records[c].name},${records[d].name}`,residual:f[a][c]*f[b][d]-f[a][d]*f[b][c],withinProduct:f[a][b]*f[c][d],crossProductMean:(f[a][c]*f[b][d]+f[a][d]*f[b][c])/2}));
    return {completeSites:columns.length,splits};
  }
  function binomial(n,k) {let value=1;for(let i=1;i<=k;i++)value=value*(n-i+1)/i;return value;}
  function restrictionTransition(length,time) {
    const change=-Math.expm1(-4*time/3),different=.25*change,away=.75*change;
    const distribution=(n,p,q)=>Array.from({length:n+1},(_,k)=>binomial(n,k)*p**k*q**(n-k));
    return Array.from({length:length+1},(_,mismatches)=>{
      const a=distribution(mismatches,1-different,different),b=distribution(length-mismatches,away,1-away),row=Array(length+1).fill(0);
      for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)row[i+j]+=a[i]*b[j];return row;
    });
  }
  function restrictionLikelihood(tree,records,length=6) {
    boundedInteger(length,1,10,'Recognition length');requireTaxa(tree,records);
    if(records.some(r=>/[^01?\-]/.test(r.sequence)))fail('Restriction likelihood requires binary site presence/absence.');
    const lookup=new Map(records.map(r=>[r.name,r.sequence])),transitions=new Map();
    for(const path of nodePaths(tree).slice(1)){const node=at(tree,path);if(!Number.isFinite(node.length)||node.length<0)fail('Restriction likelihood needs nonnegative lengths.');transitions.set(node,restrictionTransition(length,node.length));}
    const stationary=Array.from({length:length+1},(_,k)=>binomial(length,k)*.75**k*.25**(length-k));let logL=0;
    const patterns=new Map();for(let i=0;i<records[0].sequence.length;i++){const pattern=records.map(r=>r.sequence[i]).join('');const item=patterns.get(pattern);if(item)item.count++;else patterns.set(pattern,{site:i,count:1});}
    for(const {site,count} of patterns.values()) {
      function visit(node) {
        if(!node.children){const c=lookup.get(node.name)[site];return {v:stationary.map((_,k)=>c==='?'||c==='-'||(c==='1'?k===0:k!==0)?1:0),scale:0};}
        const v=stationary.map(()=>1);let scale=0;
        for(const child of node.children){
          const result=visit(child),matrix=transitions.get(child);
          for(let i=0;i<v.length;i++)v[i]*=matrix[i].reduce((s,p,j)=>s+p*result.v[j],0);
          const max=Math.max(...v);if(max===0)return {v,scale:-Infinity};
          for(let i=0;i<v.length;i++)v[i]/=max;
          scale+=result.scale+Math.log(max);
        }
        return {v,scale};
      }
      const root=visit(tree);logL+=count*(Math.log(root.v.reduce((s,x,k)=>s+x*stationary[k],0))+root.scale);
    }
    return logL;
  }
  function restrictionSearch(records,length=6) {
    if(records.length>4||records[0].sequence.length>200)fail('Restriction likelihood supports at most 4 taxa and 200 sites.');
    let best,evaluated=0;for(const tree of topologies(records.map(r=>r.name))){const r=optimizeLikelihood(tree,records,{scorer:t=>restrictionLikelihood(t,records,length)});evaluated++;if(!best||r.logLikelihood>best.logLikelihood)best=r;}return {...best,evaluated};
  }
  function escapeXml(text){return String(text).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[c]));}
  function plotTree(tree,radial=false) {
    const names=P.leafNames(tree),height=Math.max(400,names.length*28),width=900,positions=new Map();let leaf=0;
    function layout(n,depth){let y;if(n.children){n.children.forEach(c=>layout(c,depth+1));y=n.children.reduce((s,c)=>s+positions.get(c).y,0)/n.children.length;}else y=leaf++;positions.set(n,{depth,y});}layout(tree,0);
    const max=Math.max(...[...positions.values()].map(p=>p.depth),1),cx=450,cy=height/2,radius=Math.min(300,height/2-60);
    function point(n){const p=positions.get(n);if(radial){const angle=p.y/names.length*Math.PI*2-Math.PI/2,r=p.depth/max*radius;return {x:cx+r*Math.cos(angle),y:cy+r*Math.sin(angle)};}return {x:30+p.depth/max*600,y:30+p.y/(names.length-1)*(height-60)};}
    const parts=[`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="${radial?'Radial':'Rectangular'} topology diagram"><rect width="100%" height="100%" fill="#f7f8f4"/>`];
    function draw(n){const p=point(n);if(n.children)for(const c of n.children){const q=point(c);parts.push(`<path d="M ${p.x} ${p.y} ${radial?'L':'H'} ${q.x}${radial?' '+q.y:' V '+q.y}" fill="none" stroke="#719477" stroke-width="1.5"/>`);draw(c);}else parts.push(`<text x="${p.x+6}" y="${p.y+4}" font-family="sans-serif" font-size="12" fill="#285f49">${escapeXml(n.name)}</text>`);}
    draw(tree);parts.push('</svg>');return parts.join('');
  }
  function transformTree(tree,{action='ladderize',outgroup}={}) {
    const next=clone(tree);
    if(action==='ladderize'){function visit(n){if(n.children){n.children.forEach(visit);n.children.sort((a,b)=>P.leafNames(b).length-P.leafNames(a).length||P.leafNames(a).sort()[0].localeCompare(P.leafNames(b).sort()[0]));}}visit(next);return next;}
    if(action==='strip-lengths'){for(const p of nodePaths(next)){const n=at(next,p);delete n.length;delete n.height;}return next;}
    if(action!=='outgroup')fail('Unknown tree transformation.');
    const paths=nodePaths(next),leafPath=paths.find(p=>!at(next,p).children&&at(next,p).name===outgroup);
    if(!leafPath)fail('Outgroup must exactly match a leaf name.');
    const graph=new Map();function edge(a,b,l){if(!graph.has(a))graph.set(a,[]);graph.get(a).push({node:b,length:l});}
    for(const p of paths.slice(1)){const n=at(next,p),parent=at(next,p.slice(0,-1));edge(n,parent,n.length);edge(parent,n,n.length);}
    const leaf=at(next,leafPath),parent=at(next,leafPath.slice(0,-1)),limb=leaf.length;
    function orient(n,from,length){const neighbors=(graph.get(n)||[]).filter(e=>e.node!==from);const node=neighbors.length?{children:neighbors.map(e=>orient(e.node,n,e.length))}:{name:n.name};if(length!==undefined)node.length=length;if(node.children?.length===1){const child=node.children[0];if(node.length!==undefined&&child.length!==undefined)child.length+=node.length;else delete child.length;return child;}return node;}
    return {children:[orient(leaf,parent,limb===undefined?undefined:limb/2),orient(parent,leaf,limb===undefined?undefined:limb/2)]};
  }
  function parseBundle(input) {
    textInput(input);let bundle;
    try{bundle=JSON.parse(input);}catch(_){fail('Expected JSON containing "tree" and "data" text fields.');}
    if(!bundle||typeof bundle.tree!=='string'||typeof bundle.data!=='string')fail('Expected JSON containing "tree" and "data" text fields.');
    const trees=P.parseNewick(bundle.tree);if(trees.length!==1)fail('Provide exactly one tree.');
    return {tree:trees[0],data:bundle.data};
  }
  function jsonReport(report) {
    return JSON.stringify(report,(_key,value)=>{
      if(typeof value==='number'&&!Number.isFinite(value))fail('Numeric result is not finite; rescale input values or branch units. No report was exported.');
      return value;
    },2)+'\n';
  }
  function resultTree(tree,summary,report={}) {return {tree,summary,files:{'tree.nwk':P.newick(tree)+'\n','report.json':jsonReport(report)}};}
  const parsimonyPrograms=['dnapars','dnapenny','dnacomp','pars','mix','penny','dollop','dolpenny'];
  function runTask({program,input,options={}}) {
    textInput(input);
    if(parsimonyPrograms.includes(program)) {
      const dna=program.startsWith('dna'),binary=['mix','penny','dollop','dolpenny'].includes(program);
      const records=dna?P.parseAlignment(input):parseTraits(input,binary),alphabet=dna?'dna':'traits';
      const model=['dollop','dolpenny'].includes(program)?'dollo':binary?(options.model||'unordered'):(options.model||'unordered');
      if(binary&&!['unordered','irreversible','dollo'].includes(model))fail('Binary methods support unordered or irreversible transitions.');
      if(!binary&&!['unordered','ordered'].includes(model))fail('Use unordered or ordered parsimony.');
      if(dna&&model!=='unordered')fail('DNA parsimony uses unordered nucleotide changes.');
      const exact=['dnapenny','penny','dolpenny','dnacomp'].includes(program)||options.search!=='heuristic';
      const result=parsimonySearch(records,{alphabet,model,exact,objective:program==='dnacomp'?'compatible':'steps'});
      const metric = program === 'dnacomp'
        ? `${result.compatible}/${result.totalSites} compatible sites (maximize) · ${result.parsimonyChanges} parsimony changes (diagnostic only)`
        : `${result.parsimonyChanges} parsimony changes (minimize)`;
      return resultTree(result.tree,`${exact?'Exhaustive':'Stepwise + NNI heuristic'} ${model} ${program==='dnacomp'?'compatibility':'parsimony'} · ${metric} · ${result.evaluated} candidates. One best tree shown; no inferred branch lengths. ${model==='dollo'||model==='irreversible'?'Rooted, ancestral state 0; gains and losses cost one.':''}`,{...result,tree:undefined});
    }
    if(program==='protpars') {const records=P.parseAlignment(input,'protein');if(records.length>6||records[0].sequence.length>300)fail('Genetic-code protein parsimony supports at most 6 taxa and 300 sites.');const r=parsimonySearch(records,{alphabet:'protein',model:'genetic',exact:true});return resultTree(r.tree,`Genetic-code protein parsimony · ${r.score} nonsynonymous steps · ${r.evaluated} exhaustive topologies. Standard code; synonymous changes free; one-base amino-acid adjacency with shortest-path costs. No alternate genetic codes.`,{score:r.score,siteScores:r.siteScores,topologies:r.evaluated});}
    if(program==='restml') {const records=parseTraits(input,true),length=options.recognitionLength??6,r=restrictionSearch(records,length);return resultTree(r.tree,`Restriction recognition-site JC69 likelihood · log L ${r.logLikelihood.toFixed(6)}. ${length}-base motif, known site universe INCLUDING all-absent columns. No ascertainment correction, fragments or rate variation. Not suitable for observed-only restriction-site matrices.`,{logLikelihood:r.logLikelihood,topologies:r.evaluated,recognitionLength:length});}
    if(['dnaml','dnamlk','proml','promlk'].includes(program)) {
      const alphabet=program.startsWith('pro')?'protein':'dna',clock=program.endsWith('k'),records=P.parseAlignment(input,alphabet);
      const result=likelihoodSearch(records,{alphabet,clock});
      return resultTree(result.tree,`${alphabet==='dna'?'JC69':'Equal-frequency Poisson-20'} likelihood · log L ${result.logLikelihood.toFixed(6)} · ${result.evaluated} topologies · ${clock?'clock-constrained':'unrooted'}. Bounded coordinate optimization; not a guarantee of the global numerical optimum.`,{logLikelihood:result.logLikelihood,topologies:result.evaluated,model:alphabet==='dna'?'JC69':'Poisson-20',clock});
    }
    if(['fitch','kitsch'].includes(program)) {const {names,matrix}=P.parseMatrix(input),r=leastSquaresTree(names,matrix,{clock:program==='kitsch'});return resultTree(r.tree,`Nonnegative ordinary least squares · SSE ${r.sse.toPrecision(6)} · ${program==='kitsch'?'rooted clock-constrained':'unrooted'}. Unweighted objective only, not PHYLIP's default weighted Fitch–Margoliash.`,{sse:r.sse});}
    if(program==='contml') {const r=continuousSearch(parseTable(input));return resultTree(r.tree,`Independent-trait Brownian contrast likelihood · log L ${r.logLikelihood.toFixed(6)} · ${r.evaluated} topologies. Ancestral means integrated with a flat measure, bounded branch optimization; no gene-frequency likelihood or trait covariance fitting.`,{logLikelihood:r.logLikelihood,ancestralMean:r.ancestralMean,topologies:r.evaluated});}
    if(program==='restdist') {const r=restrictionDistances(parseTraits(input,true),options.recognitionLength??6);return {summary:'Shared restriction-site distance: −ln(2 shared / (present A + present B)) / recognition length. Simple no-regain approximation, not the full PHYLIP restriction model. Binary site presence only; no fragment mode.',files:{'distances.txt':P.formatMatrix(r.names,r.matrix)}};}
    if(program==='dnainvar') {const r=quartetInvariants(P.parseAlignment(input));return {summary:`JC69 pair-correlation quartet invariants · ${r.completeSites} complete columns. Reports cross-product residuals only, not Lake/Cavender tests, p-values or a selected tree. Sampling noise can make residuals nonzero.`,files:{'invariants.json':JSON.stringify(r,null,2)+'\n'}};}
    if(program==='gendist') {const table=parseTable(input,{frequencies:true}),model=options.model||'nei',r=geneDistances(table,model);return {summary:`${model} gene-frequency distance · one locus with all allele frequencies provided. No multi-locus pooling.`,files:{'distances.txt':P.formatMatrix(r.names,r.matrix)}};}
    if(program==='contrast') {const {tree,data}=parseBundle(input),r=independentContrasts(tree,parseTable(data));return {summary:`${r.contrasts.length} standardized Brownian independent contrasts. Signs depend on child order; covariance uses n−1 contrasts, no centering.`,files:{'contrasts.json':jsonReport(r)}};}
    if(program==='factor') {const r=factorTraits(parseTraits(input));return {summary:`${r.columns.length} ordered additive binary factors. Threshold coding, not arbitrary unordered-state factorization.`,files:{'factors.fasta':P.fasta(r.records),'columns.json':JSON.stringify(r.columns.map(c=>({site:c.site+1,threshold:c.threshold})),null,2)+'\n'}};}
    if(program==='clique') {const r=compatibilityClique(parseTraits(input,true));return {summary:`Maximum pairwise-compatible binary-character subset: ${r.characters.length} characters. Four-gamete criterion; missing pairs omitted. One maximum subset returned.`,files:{'clique.json':JSON.stringify(r,null,2)+'\n'}};}
    if(['drawgram','drawtree'].includes(program)) {const trees=P.parseNewick(input);if(trees.length!==1)fail('Plot one tree at a time.');return {tree:trees[0],summary:`${program==='drawtree'?'Radial':'Rectangular'} topology diagram. Edge depths, not branch-length scale; radial layout is not equal-angle unrooted inference.`,files:{'tree.svg':plotTree(trees[0],program==='drawtree')}};}
    if(program==='retree') {const trees=P.parseNewick(input);if(trees.length!==1)fail('Edit one tree at a time.');const tree=transformTree(trees[0],options);tree.units='input branch-length units';return resultTree(tree,`Tree ${options.action||'ladderize'} transformation. Outgroup rerooting preserves supplied edge distances; no phylogenetic inference.`);}
    if(['dnamove','move','dolmove'].includes(program)) {
      const {tree,data}=parseBundle(input),alphabet=program==='dnamove'?'dna':'traits',model=program==='dolmove'?'dollo':'unordered';
      const records=alphabet==='dna'?P.parseAlignment(data):parseTraits(data,true),score=parsimonyScore(tree,records,{alphabet,model});
      if(records.length>30||records[0].sequence.length>2000)fail('Topology exploration supports at most 30 taxa and 2000 sites.');
      const candidates=nniNeighbors(tree,{rooted:model==='dollo'}).map(t=>({tree:t,...parsimonyScore(t,records,{alphabet,model})})).sort((a,b)=>a.score-b.score);
      const chosen=options.action==='best-nni'&&candidates[0]?.score<score.score?candidates[0].tree:tree;
      const outputScore=parsimonyScore(chosen,records,{alphabet,model});
      return resultTree(chosen,`${model} topology explorer · input score ${score.score} · output score ${outputScore.score} · best adjacent NNI ${candidates[0]?.score??score.score}. Minimize parsimony changes; moved topologies have no inferred lengths/support. Not a legacy terminal emulator.`,{input:score,output:outputScore,action:options.action||'score',objective:{metric:'parsimonyChanges',direction:'minimize',value:outputScore.score},neighbors:candidates.map(c=>({score:c.score,newick:P.newick(c.tree)}))});
    }
    fail('This PHYLIP program has not been implemented in JavaScript.');
  }
  P.registerRunner(runTask);
  return {parseTraits,parseTable,topologies,nniNeighbors,parsimonyScore,parsimonySearch,geneDistances,independentContrasts,factorTraits,compatibilityClique,logLikelihood,optimizeLikelihood,likelihoodSearch,leastSquaresTree,plotTree,transformTree,brownianLikelihood,continuousSearch,restrictionDistances,quartetInvariants,proteinCosts,restrictionTransition,restrictionLikelihood,restrictionSearch,runTask};
});
