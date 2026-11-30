/* Independent reference definitions: no Phoenix calls in any oracle. */
const P = require('../analysis');
const A = require('../advanced');
const tree = text => P.parseNewick(text)[0];
const dna = text => P.parseFasta(text);
const traits = text => A.parseTraits(text);
const table = text => A.parseTable(text);
const cases = [];
function add(id, definition, input, expected, actual, derivation, establishes, doesNotEstablish, tolerance = 1e-10) {
  cases.push({id, definition, input, expected, actual, derivation, establishes, doesNotEstablish, tolerance});
}
// Exhaustive assignment enumeration, not Sankoff/Fitch recursion. Rooted quartet:
// nodes 0=root,1=ab,2=cd,3=a,4=b,5=c,6=d; virtual ancestor fixed to 0 for Dollo.
const edges = [[0,1],[0,2],[1,3],[1,4],[2,5],[2,6]];
function assignmentMinimum(tips, dollo = false) {
  let best = Infinity;
  const leaves = tips.map(c => c === '?' ? [0,1] : [Number(c)]);
  for (let internal = 0; internal < 8; internal++) {
    for (const a of leaves[0]) for (const b of leaves[1]) for (const c of leaves[2]) for (const d of leaves[3]) {
      const states = [internal&1,(internal>>1)&1,(internal>>2)&1,a,b,c,d];
      let gains = dollo ? states[0] : 0, losses = 0, changes = dollo ? states[0] : 0;
      for (const [u,v] of edges) if (states[u] !== states[v]) { changes++; if (states[u] === 0) gains++; else losses++; }
      if (!dollo || gains <= 1) best = Math.min(best, changes);
    }
  }
  return best;
}
const quartet = '((a,b),(c,d));';
const patterns = [];
for (const a of ['0','1','?']) for (const b of ['0','1','?']) for (const c of ['0','1','?']) for (const d of ['0','1','?']) patterns.push([a,b,c,d]);
for (const model of ['unordered','dollo','irreversible']) {
  const selected = model === 'irreversible' ? null : patterns;
  if (!selected) continue;
  add(`R-${model === 'dollo' ? 'DOLLO' : 'FITCH'}-81`,
    model === 'dollo' ? 'One 0→1 gain maximum, ancestor 0; gain and losses each cost one.' : 'Minimum unordered binary changes on a fixed tree.',
    {tree:quartet, tipPatterns:selected}, selected.map(p => assignmentMinimum(p,model === 'dollo')),
    () => selected.map(p => A.parsimonyScore(tree(quartet),p.map((sequence,i)=>({name:'abcd'[i],sequence})),{alphabet:'traits',model}).score),
    'Enumerate all 8 internal binary assignments and every missing-tip completion; count edge events directly. For Dollo also count the virtual-ancestor gain and reject >1 gain.',
    'All 81 binary/missing patterns on this rooted quartet match a non-DP oracle.',
    'Not all tree sizes; Dollo event count differs from PHYLIP loss-only reporting.',0);
}
const compInput='>a\nAAA\n>b\nAAC\n>c\nCCA\n>d\nCCC';
add('R-DNACOMP','Maximize columns at the unordered minimum (#observed states − 1).',
  {alignment:compInput}, {compatible:2,totalSites:3,parsimonyChanges:4,objective:{metric:'compatibleSites',direction:'maximize',value:2}},
  () => {const r=JSON.parse(P.runTask({program:'dnacomp',input:compInput}).files['report.json']);return {compatible:r.compatible,totalSites:r.totalSites,parsimonyChanges:r.parsimonyChanges,objective:r.objective};},
  'Columns 1/2 support ab|cd, column 3 supports ac|bd. The three quartet trees give compatible counts 2,1,0 and parsimony totals 4,5,6. PHYLIP 3.697 independently reports 2.0 compatible sites.',
  'Objective is a maximized site count, not the diagnostic substitution total.', 'Not PHYLIP tree-search path, weights or tree-comparison tests.',0);
add('R-DNAPARS-PHYLIP','Minimum equal-cost nucleotide changes.',
  {alignment:'>a\nA\n>b\nA\n>c\nC\n>d\nC'},1,
  () => A.parsimonySearch(dna('>a\nA\n>b\nA\n>c\nC\n>d\nC')).score,
  'One change on the ab|cd internal edge; zero is impossible because both A and C occur. Original PHYLIP 3.697 DNAPARS reports 1.000.',
  'Small complete-data optimum agrees with a lower bound and original executable.', 'Not heuristic search equivalence on larger data.',0);
add('R-PROTPARS-SERINE','Count nonsynonymous genetic-code steps, preserving disconnected serine families.',
  {tree:'(a,b,c);',alignment:'>a\nF\n>b\nS\n>c\nN'},3,
  () => A.parsimonyScore(tree('(a,b,c);'),P.parseFasta('>a\nF\n>b\nS\n>c\nN','protein'),{alphabet:'protein',model:'genetic'}).score,
  'F is TTT/TTC; N is AAT/AAC. Serine TC* and AG[TC] cannot be identified at zero cost. Enumerating codon paths gives a minimum of 3 total nonsynonymous changes; original PHYLIP 3.697 PROTPARS reports 3.000.',
  'Regression against the serine-state merging defect and an original-program result.', 'Not alternate codes, deletion-state costs or full PROTPARS compatibility.',0);
function starProbability(k,times) {
  // Three distinct observed states: root equals one observed state or one of k−3 others.
  const same=times.map(t=>1/k+(1-1/k)*Math.exp(-k*t/(k-1)));
  const diff=times.map(t=>-Math.expm1(-k*t/(k-1))/k);
  return (same[0]*diff[1]*diff[2]+diff[0]*same[1]*diff[2]+diff[0]*diff[1]*same[2]+(k-3)*diff[0]*diff[1]*diff[2])/k;
}
for (const [id,k,alphabet,alignment] of [['DNA',4,'dna','>a\nA\n>b\nC\n>c\nG'],['PROTEIN',20,'protein','>a\nF\n>b\nS\n>c\nN']]) {
  add(`R-${id}-LIKELIHOOD`,'Uniform equilibrium equal-rates CTMC site likelihood.',
    {tree:'(a:0.1,b:0.2,c:0.3);',alignment},Math.log(starProbability(k,[.1,.2,.3])),
    () => A.logLikelihood(tree('(a:.1,b:.2,c:.3);'),P.parseFasta(alignment,alphabet),alphabet),
    `Partition root states into the three observed states and ${k-3} other states; add the four closed-form probability terms. No pruning algorithm in the oracle.`,
    'Fixed-tree likelihood, equilibrium weights and rate scaling.', 'Not parameter fitting, empirical protein models or global optimization.');
}
add('R-TINY-JC','Positive JC69 mismatch likelihood on a very short path.',
  {tree:'(a:1e-20,b:1e-20);',alignment:'>a\nA\n>b\nC'},Math.log(-Math.expm1(-4*2e-20/3)/16),
  () => A.logLikelihood(tree('(a:1e-20,b:1e-20);'),dna('>a\nA\n>b\nC')),
  'Semigroup: total path t=2e−20; stationary joint probability = (1−exp(−4t/3))/16, evaluated without subtractive cancellation.',
  'Tiny nonzero lengths must not become impossible patterns.', 'Not arbitrary precision below IEEE-754 subnormal range.');
const brownianData='3 1\na 0\nb 2\nc 4';
add('R-BROWNIAN-GAUSSIAN','Brownian likelihood with ancestral mean integrated under a flat measure.',
  {tree:'((a:1,b:1):1,c:1);',data:brownianData},-Math.log(2*Math.PI)-.5*Math.log(5)-.5*(28/5),
  () => A.brownianLikelihood(tree('((a:1,b:1):1,c:1);'),table(brownianData)).logLikelihood,
  'Use anchor differences y=(b−a,c−a)=(2,4). Their covariance is V=[[2,1],[1,3]], det V=5, and yᵀV⁻¹y=28/5. The bivariate Gaussian log density is −ln(2π)−ln(5)/2−14/5. This oracle never calls the contrast routine.',
  'Normalization, quadratic term and independent multivariate-normal equivalence.', 'Not full CONTML gene-frequency mode or optimizer convergence.');
add('R-CONTML-PHYLIP','Original CONTML fixed-tree objective, omitting the Gaussian constant.',
  {phylipTree:'(a:1,b:1,c:2);',phoenixTree:'((a:1,b:1):1,c:1);',data:brownianData,commands:'C U L Y'},-3.60472,
  () => A.brownianLikelihood(tree('((a:1,b:1):1,c:1);'),table(brownianData)).logLikelihood+Math.log(2*Math.PI),
  'Original PHYLIP 3.697 fixed supplied lengths gives −3.60472. Source contml.c sumlikely omits −(n−1)p ln(2π)/2; add ln(2π) to the normalized Phoenix result for n=3,p=1.',
  'Same quadratic and determinant terms after an explicitly stated normalization conversion.', 'Not equality of raw reported likelihoods, gene-frequency modes or optimized lengths.',2e-6);
add('R-PIC','Standardized independent contrasts and uncentered contrast covariance.',
  {tree:'((a:1,b:1):1,c:1);',data:brownianData}, {contrasts:[[-Math.sqrt(2)],[-3/Math.sqrt(2.5)]],root:[2.8],covariance:[[2.8]]},
  () => A.independentContrasts(tree('((a:1,b:1):1,c:1);'),table(brownianData)),
  'First contrast (0−2)/√2, mean 1, propagated length 1+1/2. Second contrast (1−4)/√2.5; root mean (1+1.5·4)/2.5=2.8. Mean contrast square (2+3.6)/2=2.8. PHYLIP CONTRAST reports covariance 2.8000.',
  'Variance propagation, normalization and covariance denominator.', 'Not significance tests or trait covariance model adequacy.');
function motifProbability() {
  const times=[.1,.2,.3],observed=[1,0,1];let result=0;
  for (const x of 'ACGT') for (const y of 'ACGT') {
    let contribution=1/16;
    for (let tip=0;tip<3;tip++) {
      const t=times[tip],different=-Math.expm1(-4*t/3)/4,same=1-3*different;
      const present=(x==='A'?same:different)*(y==='A'?same:different);
      contribution*=observed[tip]?present:1-present;
    }
    result+=contribution;
  }
  return result;
}
add('R-RESTRICTION-FULL-MOTIF','Unascertained two-base recognition-site likelihood under independent JC69 bases.',
  {tree:'(a:.1,b:.2,c:.3);',alignment:'>a\n1\n>b\n0\n>c\n1',recognitionLength:2},Math.log(motifProbability()),
  () => A.restrictionLikelihood(tree('(a:.1,b:.2,c:.3);'),traits('>a\n1\n>b\n0\n>c\n1'),2),
  'Enumerate all 16 literal ancestral DNA dimers at equilibrium 1/16. For each tip calculate Pr(motif AA) as a product of two single-base probabilities, then complement for absence. Sum root contributions. No mismatch-count transition or Phoenix pruning oracle.',
  'Lumped hidden-mismatch likelihood agrees with full DNA motif enumeration.', 'Not ascertainment correction or original RESTML output compatibility.');
add('R-CLIQUE','Binary pairwise compatibility excludes the presence of all four gametes.',
  {alignment:'>a\n00\n>b\n01\n>c\n10\n>d\n11'},1,
  () => A.compatibilityClique(traits('>a\n00\n>b\n01\n>c\n10\n>d\n11')).characters.length,
  '00,01,10,11 all occur, so the two characters conflict. Either one alone is compatible; maximum size is one.',
  'Four-gamete criterion and clique objective on a hand-verifiable graph.', 'Not jointly completed perfect phylogeny with missing states.',0);
const invariantInput='>a\nAAAAAA\n>b\nAAAACC\n>c\nCCCCAA\n>d\nCCCCCC';
add('R-INVARIANTS','JC69 pair-correlation cross products, not Lake/Cavender statistics.',
  {alignment:invariantInput},[-8/81,16/81,8/27],
  () => A.quartetInvariants(dna(invariantInput)).splits.map(s=>s.residual),
  'Mismatch fractions AB=CD=1/3, AC=BD=2/3, AD=BC=1. Thus fAB=fCD=5/9, fAC=fBD=1/9, fAD=fBC=−1/3. Substitute into the three cross-product residuals.',
  'Residual values, signs and split indexing on a nonzero example.', 'Not a significance test or evidence that this sample satisfies JC69.');
add('R-FACTOR','Threshold recoding of ordered states.',
  {alignment:'>a\n02\n>b\n31'},['00011','11110'],
  () => A.factorTraits(traits('>a\n02\n>b\n31')).records.map(r=>r.sequence),
  'Character 1 thresholds ≥1,≥2,≥3; character 2 thresholds ≥1,≥2. State 0→000, 3→111, 2→11, 1→10.',
  'Correct explicit factor states and ordering.', 'Not general PHYLIP character-state tree input.',0);
function patristicMatrix(t) {
  // Test-only graph paths; never calls Phoenix tree-distance functions.
  const paths=new Map();function visit(n,path){if(n.children)n.children.forEach(c=>visit(c,[...path,c]));else paths.set(n.name,path);}visit(t,[]);
  const names=[...paths.keys()].sort();
  return names.map(x=>names.map(y=>{const left=paths.get(x),right=paths.get(y);return [...left,...right].filter(n=>left.includes(n)!==right.includes(n)).reduce((s,n)=>s+n.length,0);}));
}
add('R-REROOT','Outgroup rerooting preserves edge-path distances.',
  {tree:'((a:1,b:2):3,(c:4,d:5):6);',outgroup:'c'},[[0,3,14,15],[3,0,15,16],[14,15,0,9],[15,16,9,0]],
  () => patristicMatrix(A.transformTree(tree('((a:1,b:2):3,(c:4,d:5):6);'),{action:'outgroup',outgroup:'c'})),
  'Add known path lengths: ab=1+2=3, ac=1+3+6+4=14, ad=15, bc=15, bd=16, cd=4+5=9.',
  'Numerical path preservation, not merely identical leaf labels.', 'Not biological justification of the chosen root.',0);
add('R-ENUMERATION','Counts of fully resolved labeled trees.',
  {taxa:[2,3,4,5,6]},[[1,1],[1,3],[3,15],[15,105],[105,945]],
  () => [2,3,4,5,6].map(n=>{const names=Array.from({length:n},(_,i)=>'t'+i);return [[...A.topologies(names)].length,[...A.topologies(names,true)].length];}),
  'Unrooted count (2n−5)!!, rooted count (2n−3)!!; insertion-edge factors produce the displayed constants.',
  'Completeness by count on these sizes; separate tests inspect uniqueness and quartet splits.', 'Not exhaustive feasibility at arbitrary taxon counts.',0);
add('R-OLS-KKT','Nonnegative unweighted pairwise least squares.',
  {names:['a','b','c'],matrix:[[0,1,1],[1,0,5],[1,5,0]]},3,
  () => A.leastSquaresTree(['a','b','c'],[[0,1,1],[1,0,5],[1,5,0]]).sse,
  'With a-limb constrained to zero, symmetry gives b=c=x. Minimize 2(x−1)²+(2x−5)²; derivative 12x−24 gives x=2 and SSE=3. KKT derivative at a=0 is nonnegative.',
  'OLS objective and a nonnegative boundary optimum.', 'Not weighted Fitch–Margoliash or all-topology convergence.',1e-8);
module.exports={cases,assignmentMinimum,patristicMatrix};
