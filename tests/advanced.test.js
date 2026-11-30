const {test}=require('node:test');
const a=require('node:assert/strict');
const P=require('../analysis');
const A=require('../advanced');
const configs=require('../workflows');
const tree=s=>P.parseNewick(s)[0];
const near=(x,y,tol=1e-8)=>a.ok(Math.abs(x-y)<tol,`${x} != ${y}`);
const traits=s=>A.parseTraits(s);
const dna=P.parseFasta('>a\nAAAA\n>b\nAAAA\n>c\nTTTT\n>d\nTTTT');
const quartet=tree('((a,b),(c,d));');
for(const [n,unrooted,rooted] of [[2,1,1],[3,1,3],[4,3,15],[5,15,105],[6,105,945]]) {
 test(`enumerates ${(2*n-5)}!! = ${unrooted} unrooted ${n}-taxon trees`,()=>a.equal([...A.topologies(Array.from({length:n},(_,i)=>'t'+i))].length,unrooted));
 test(`enumerates ${rooted} rooted ${n}-taxon trees`,()=>a.equal([...A.topologies(Array.from({length:n},(_,i)=>'t'+i),true)].length,rooted));
}
test('unrooted topology enumeration has unique splits',()=>{const trees=[...A.topologies(['a','b','c','d','e'])];a.equal(new Set(trees.map(t=>[...P.clades(t,true)].sort().join('|'))).size,15);});
test('Sankoff DNA split fixture: four changes',()=>a.equal(A.parsimonyScore(quartet,dna).score,4));
test('Sankoff discordant DNA fixture: eight changes',()=>a.equal(A.parsimonyScore(tree('((a,c),(b,d));'),dna).score,8));
test('exact parsimony recovers unique quartet split',()=>a.equal(P.robinsonFoulds(A.parsimonySearch(dna).tree,quartet),0));
test('exact parsimony reports optimal score and candidates',()=>{const r=A.parsimonySearch(dna);a.equal(r.score,4);a.equal(r.evaluated,3);a.equal(r.tied,1);});
test('constant parsimony ties every unrooted quartet topology',()=>a.equal(A.parsimonySearch(P.parseFasta('>a\nA\n>b\nA\n>c\nA\n>d\nA')).tied,3));
test('parsimony missing DNA states cost no forced change',()=>a.equal(A.parsimonyScore(tree('(a,b);'),P.parseFasta('>a\nN-?\n>b\nAAA')).score,0));
test('ordered 0→3 trait costs three steps',()=>a.equal(A.parsimonyScore(tree('(a,b);'),traits('>a\n0\n>b\n3'),{alphabet:'traits',model:'ordered'}).score,3));
test('unordered 0→3 trait costs one step',()=>a.equal(A.parsimonyScore(tree('(a,b);'),traits('>a\n0\n>b\n3'),{alphabet:'traits'}).score,1));
test('irreversible all-ones character includes ancestral gain',()=>a.equal(A.parsimonyScore(tree('(a,b);'),traits('>a\n1\n>b\n1'),{alphabet:'traits',model:'irreversible'}).score,1));
test('irreversible scattered ones use repeated gains',()=>a.equal(A.parsimonyScore(tree('((a,b),(c,d));'),traits('>a\n1\n>b\n0\n>c\n1\n>d\n0'),{alphabet:'traits',model:'irreversible'}).score,2));
test('Dollo scattered ones require one gain and two losses',()=>a.equal(A.parsimonyScore(tree('((a,b),(c,d));'),traits('>a\n1\n>b\n0\n>c\n1\n>d\n0'),{alphabet:'traits',model:'dollo'}).score,3));
test('Dollo all zeros has no events',()=>a.equal(A.parsimonyScore(tree('(a,b);'),traits('>a\n0\n>b\n0'),{alphabet:'traits',model:'dollo'}).score,0));
test('Dollo shared clade has one gain',()=>a.equal(A.parsimonyScore(quartet,traits('>a\n1\n>b\n1\n>c\n0\n>d\n0'),{alphabet:'traits',model:'dollo'}).score,1));
test('Dollo missing tips can avoid losses',()=>a.equal(A.parsimonyScore(quartet,traits('>a\n1\n>b\n?\n>c\n0\n>d\n-'),{alphabet:'traits',model:'dollo'}).score,1));
test('heuristic parsimony is deterministic and returns all taxa',()=>{const one=A.parsimonySearch(dna,{exact:false});a.equal(P.newick(one.tree),P.newick(A.parsimonySearch(dna,{exact:false}).tree));a.deepEqual(P.leafNames(one.tree).sort(),['a','b','c','d']);});
test('heuristic NNI does not worsen stepwise best on quartet',()=>a.equal(A.parsimonySearch(dna,{exact:false}).score,4));
test('parsimony rejects mismatched tree taxa',()=>a.throws(()=>A.parsimonyScore(tree('(x,y);'),dna),/same/));
test('parsimony rejects unknown model',()=>a.throws(()=>A.parsimonyScore(quartet,dna,{model:'fake'}),/model/));
test('Dollo rejects multistate data',()=>a.throws(()=>A.parsimonyScore(tree('(a,b);'),traits('>a\n2\n>b\n0'),{alphabet:'traits',model:'dollo'}),/binary/));
test('exact parsimony enforces taxon budget',()=>a.throws(()=>A.parsimonySearch(P.parseFasta(Array.from({length:8},(_,i)=>`>t${i}\nA`).join('\n'))),/at most 7/));
test('root-sensitive exact search has smaller budget',()=>a.throws(()=>A.parsimonySearch(traits(Array.from({length:7},(_,i)=>`>t${i}\n0`).join('\n')),{alphabet:'traits',model:'dollo'}),/at most 6/));
test('NNI candidates preserve leaf set and input tree',()=>{const copy=P.newick(quartet);for(const n of A.nniNeighbors(quartet))a.deepEqual(P.leafNames(n).sort(),['a','b','c','d']);a.equal(P.newick(quartet),copy);});
test('compatibility score identifies all perfect split columns',()=>a.equal(A.parsimonySearch(dna,{objective:'compatible'}).compatible,4));
for(const [name,input,error] of [
 ['no header','001\n111',/headers/],['single taxon','>a\n01',/2–100/],['duplicate','>a\n01\n>a\n01',/unique/],
 ['unequal','>a\n01\n>b\n0',/equal/],['bad state','>a\nA\n>b\n0',/states/],['blank','',/nonempty/]
])test(`trait parser rejects ${name}`,()=>a.throws(()=>traits(input),error));
test('binary trait parser rejects state 2',()=>a.throws(()=>A.parseTraits('>a\n2\n>b\n0',true),/Binary/));
test('trait parser accepts whitespace and missing states',()=>a.equal(traits('>a\n0 1 ? -\n>b\n1010')[0].sequence,'01?-'));
for(const [name,input,error] of [
 ['bad header','a 0 1',/header/],['missing row','2 1\na 1',/dimensions/],['nonfinite','2 1\na Infinity\nb 1',/finite/],
 ['duplicate name','2 1\na 1\na 2',/unique/],['short row','2 2\na 1\nb 1 2',/declared/],['nonnumeric','2 1\na hi\nb 2',/finite/]
])test(`numeric parser rejects ${name}`,()=>a.throws(()=>A.parseTable(input),error));
test('numeric table supports negatives and exponents',()=>a.deepEqual(A.parseTable('2 2\na -1 1e-2\nb +2 3').values,[[-1,.01],[2,3]]));
test('frequency parser rejects nonunit sums',()=>a.throws(()=>A.parseTable('2 2\na .2 .2\nb .5 .5',{frequencies:true}),/sum/));
test('frequency parser rejects negative probabilities',()=>a.throws(()=>A.parseTable('2 2\na -1 2\nb .5 .5',{frequencies:true}),/\[0,1\]/));
for(const model of ['nei','chord','reynolds'])test(`gene ${model} identical populations distance zero`,()=>near(A.geneDistances(A.parseTable('2 2\na .3 .7\nb .3 .7',{frequencies:true}),model).matrix[0][1],0));
test('Nei analytical identity fixture',()=>{const r=A.geneDistances(A.parseTable('2 2\na 1 0\nb .5 .5',{frequencies:true}));near(r.matrix[0][1],-.5*Math.log(.5));});
test('chord disjoint allele fixture',()=>near(A.geneDistances(A.parseTable('2 2\na 1 0\nb 0 1',{frequencies:true}),'chord').matrix[0][1],Math.sqrt(2)));
test('Reynolds disjoint allele fixture',()=>near(A.geneDistances(A.parseTable('2 2\na 1 0\nb 0 1',{frequencies:true}),'reynolds').matrix[0][1],1));
test('Nei rejects no shared alleles',()=>a.throws(()=>A.geneDistances(A.parseTable('2 2\na 1 0\nb 0 1',{frequencies:true})),/infinite/));
test('gene distance rejects unknown model',()=>a.throws(()=>A.geneDistances({names:[],values:[]},'bad'),/model/));
test('PIC two-tip analytical standardized contrast',()=>{const r=A.independentContrasts(tree('(a:1,b:3);'),A.parseTable('2 1\na 1\nb 5'));near(r.contrasts[0][0],-2);near(r.root[0],2);near(r.covariance[0][0],4);});
test('PIC produces n−1 contrasts for each trait',()=>{const r=A.independentContrasts(tree('((a:1,b:1):1,c:1);'),A.parseTable('3 2\na 1 2\nb 3 4\nc 5 6'));a.equal(r.contrasts.length,2);a.equal(r.contrasts[0].length,2);});
test('PIC rejects zero branch',()=>a.throws(()=>A.independentContrasts(tree('(a:0,b:1);'),A.parseTable('2 1\na 1\nb 2')),/positive/));
test('PIC rejects absent branch',()=>a.throws(()=>A.independentContrasts(tree('(a,b);'),A.parseTable('2 1\na 1\nb 2')),/positive/));
test('PIC rejects polytomy',()=>a.throws(()=>A.independentContrasts(tree('(a:1,b:1,c:1);'),A.parseTable('3 1\na 1\nb 2\nc 3')),/bifurcating/));
test('factor threshold coding known ordered states',()=>{const r=A.factorTraits(traits('>a\n02\n>b\n31'));a.deepEqual(r.records.map(r=>r.sequence),['00011','11110']);});
test('factor missing values stay missing',()=>a.equal(A.factorTraits(traits('>a\n?\n>b\n2')).records[0].sequence,'??'));
test('factor coding preserves ordered L1 distance',()=>{const r=A.factorTraits(traits('>a\n03\n>b\n21'));a.equal([...r.records[0].sequence].filter((c,i)=>c!==r.records[1].sequence[i]).length,4);});
test('factor rejects no observed nonzero state',()=>a.throws(()=>A.factorTraits(traits('>a\n0\n>b\n0')),/No variable/));
test('clique four-gamete pair cannot both be retained',()=>a.equal(A.compatibilityClique(traits('>a\n00\n>b\n01\n>c\n10\n>d\n11')).characters.length,1));
test('clique retains fully compatible columns',()=>a.equal(A.compatibilityClique(traits('>a\n000\n>b\n001\n>c\n011\n>d\n111')).characters.length,3));
test('clique accepts omitted missing pairs',()=>a.equal(A.compatibilityClique(traits('>a\n00\n>b\n01\n>c\n1?')).characters.length,2));
test('clique rejects oversized exact problem',()=>a.throws(()=>A.compatibilityClique(traits('>a\n'+'0'.repeat(33)+'\n>b\n'+'1'.repeat(33))),/32/));
// Independent likelihood fixtures, not comparisons against PHYLIP.
test('JC69 two-tip analytical likelihood',()=>{const r=P.parseFasta('>a\nA\n>b\nA'),t=.3;near(A.logLikelihood(tree(`(a:${t/2},b:${t/2});`),r),Math.log(.25*(.25+.75*Math.exp(-4*t/3))));});
test('JC69 differing tips analytical likelihood',()=>{const r=P.parseFasta('>a\nA\n>b\nC'),t=.3;near(A.logLikelihood(tree(`(a:${t/2},b:${t/2});`),r),Math.log(.25*(.25-.25*Math.exp(-4*t/3))));});
test('Poisson-20 two-tip analytical likelihood',()=>{const r=P.parseFasta('>a\nA\n>b\nA','protein');near(A.logLikelihood(tree('(a:.1,b:.2);'),r,'protein'),Math.log(1/20*(1/20+19/20*Math.exp(-20*.3/19))));});
test('all missing likelihood is log one',()=>near(A.logLikelihood(tree('(a:.1,b:.2);'),P.parseFasta('>a\nN\n>b\n?')),0));
test('likelihood handles repeated patterns by exact multiplicity',()=>{const one=A.logLikelihood(tree('(a:.1,b:.2);'),P.parseFasta('>a\nA\n>b\nC'));near(A.logLikelihood(tree('(a:.1,b:.2);'),P.parseFasta('>a\nAAA\n>b\nCCC')),3*one);});
test('likelihood impossible zero-length pattern is negative infinity',()=>a.equal(A.logLikelihood(tree('(a:0,b:0);'),P.parseFasta('>a\nA\n>b\nC')),-Infinity));
test('likelihood rejects negative branch lengths',()=>a.throws(()=>A.logLikelihood(tree('(a:-1,b:1);'),P.parseFasta('>a\nA\n>b\nC')),/nonnegative/));
test('likelihood rejects missing branch lengths',()=>a.throws(()=>A.logLikelihood(tree('(a,b);'),P.parseFasta('>a\nA\n>b\nC')),/nonnegative/));
test('branch optimization does not mutate topology input',()=>{const raw=tree('(a,b);'),before=P.newick(raw);A.optimizeLikelihood(raw,P.parseFasta('>a\nAAAA\n>b\nAAAT'));a.equal(P.newick(raw),before);});
test('branch optimization improves fixed initial likelihood',()=>{const r=P.parseFasta('>a\nAAAAAAAAAA\n>b\nAAAAAAAATT'),t=tree('(a:.1,b:.1);');a.ok(A.optimizeLikelihood(t,r).logLikelihood>=A.logLikelihood(t,r)-1e-8);});
test('clock optimization yields equal root-to-tip distance',()=>{const r=A.likelihoodSearch(P.parseFasta('>a\nAAAA\n>b\nAAAT\n>c\nAATT'),{clock:true});const lengths=[];function visit(n,d){if(!n.children)lengths.push(d);else n.children.forEach(c=>visit(c,d+c.length));}visit(r.tree,0);lengths.forEach(v=>near(v,lengths[0]));});
test('likelihood search enforces taxon limit',()=>a.throws(()=>A.likelihoodSearch(P.parseFasta(Array.from({length:6},(_,i)=>`>t${i}\nA`).join('\n'))),/at most 5/));
test('OLS fits additive quartet distances',()=>{const m=[[0,2,6,6],[2,0,6,6],[6,6,0,2],[6,6,2,0]];const r=A.leastSquaresTree(['a','b','c','d'],m);a.ok(r.sse<1e-10);a.equal(P.robinsonFoulds(r.tree,quartet),0);});
test('clock OLS fits an ultrametric fixture',()=>{const r=A.leastSquaresTree(['a','b','c'],[[0,2,6],[2,0,6],[6,6,0]],{clock:true});a.ok(r.sse<1e-5,r.sse);});
test('Brownian integrated two-tip analytical density',()=>near(A.brownianLikelihood(tree('(a:1,b:1);'),A.parseTable('2 1\na 0\nb 2')).logLikelihood,-.5*(Math.log(4*Math.PI)+2)));
test('Brownian independent traits add their log likelihoods',()=>{const t=tree('(a:1,b:1);'),one=A.brownianLikelihood(t,A.parseTable('2 1\na 0\nb 2')).logLikelihood;near(A.brownianLikelihood(t,A.parseTable('2 2\na 0 0\nb 2 2')).logLikelihood,2*one);});
test('Brownian integrated likelihood invariant to split of degree-two root edge',()=>{const table=A.parseTable('2 1\na 0\nb 2');near(A.brownianLikelihood(tree('(a:1,b:1);'),table).logLikelihood,A.brownianLikelihood(tree('(a:.2,b:1.8);'),table).logLikelihood);});
test('restriction distance analytical shared-site formula',()=>near(A.restrictionDistances(traits('>a\n110\n>b\n101'),6).matrix[0][1],Math.log(2)/6));
test('restriction distance identical pattern is zero',()=>a.equal(A.restrictionDistances(traits('>a\n110\n>b\n110')).matrix[0][1],0));
test('restriction distance rejects no shared present sites',()=>a.throws(()=>A.restrictionDistances(traits('>a\n10\n>b\n01')),/undefined/));
test('restriction distance omits missing columns pairwise',()=>near(A.restrictionDistances(traits('>a\n11?0\n>b\n1011'),2).matrix[0][1],Math.log(2)/2));
test('invariants require four taxa',()=>a.throws(()=>A.quartetInvariants(P.parseFasta('>a\nA\n>b\nA')),/four/));
test('invariants identical quartet is unresolved with zero residuals',()=>A.quartetInvariants(P.parseFasta('>a\nA\n>b\nA\n>c\nA\n>d\nA')).splits.forEach(s=>a.equal(s.residual,0)));
test('invariants exclude incomplete columns consistently',()=>a.equal(A.quartetInvariants(P.parseFasta('>a\nAN\n>b\nAA\n>c\nAA\n>d\nAA')).completeSites,1));
test('genetic-code costs symmetric with zero diagonal',()=>{const m=A.proteinCosts();for(let i=0;i<20;i++)for(let j=0;j<20;j++){a.equal(m[i][j],m[j][i]);if(i===j)a.equal(m[i][j],0);else a.ok(m[i][j]>=1);}});
test('genetic-code one-base F→L has unit nonsynonymous cost',()=>{const aa='ACDEFGHIKLMNPQRSTVWY';a.equal(A.proteinCosts()[aa.indexOf('F')][aa.indexOf('L')],1);});
test('genetic-code parsimony does not treat amino acids as DNA',()=>a.equal(A.parsimonyScore(tree('(a,b);'),P.parseFasta('>a\nF\n>b\nL','protein'),{alphabet:'protein',model:'genetic'}).score,1));
for(const r of [1,4,6,10]) {
 test(`restriction r=${r} transition at time zero is identity`,()=>A.restrictionTransition(r,0).forEach((row,i)=>row.forEach((v,j)=>near(v,i===j?1:0))));
 test(`restriction r=${r} rows sum to one`,()=>A.restrictionTransition(r,.3).forEach(row=>near(row.reduce((s,v)=>s+v,0),1)));
}
test('restriction transition r=1 JC69 analytical entries',()=>{const m=A.restrictionTransition(1,.2),e=Math.exp(-4*.2/3);near(m[0][0],.25+.75*e);near(m[1][0],.25-.25*e);});
test('restriction transition semigroup',()=>{const x=A.restrictionTransition(4,.2),y=A.restrictionTransition(4,.3),z=A.restrictionTransition(4,.5);for(let i=0;i<5;i++)for(let j=0;j<5;j++)near(x[i].reduce((s,v,k)=>s+v*y[k][j],0),z[i][j]);});
test('restriction zero-time present-state stationary probability',()=>near(A.restrictionLikelihood(tree('(a:0,b:0);'),traits('>a\n1\n>b\n1'),6),Math.log(.25**6)));
test('restriction zero-time absent-state stationary probability',()=>near(A.restrictionLikelihood(tree('(a:0,b:0);'),traits('>a\n0\n>b\n0'),6),Math.log(1-.25**6)));
test('restriction all-missing log likelihood zero',()=>near(A.restrictionLikelihood(tree('(a:.1,b:.2);'),traits('>a\n?\n>b\n-'),6),0));
test('restriction differing zero-time states are impossible',()=>a.equal(A.restrictionLikelihood(tree('(a:0,b:0);'),traits('>a\n1\n>b\n0'),6),-Infinity));
function distances(t) {
 const map=new Map();function visit(n,path){if(n.children)n.children.forEach(c=>visit(c,[...path,c]));else map.set(n.name,path);}visit(t,[]);const names=[...map.keys()].sort();return names.map(a=>names.map(b=>{const x=map.get(a),y=map.get(b);return [...x,...y].filter(n=>!(x.includes(n)&&y.includes(n))).reduce((s,n)=>s+n.length,0);}));
}
test('outgroup rerooting preserves pairwise path lengths',()=>{const t=tree('((a:1,b:2):3,(c:4,d:5):6);'),r=A.transformTree(t,{action:'outgroup',outgroup:'c'});a.deepEqual(distances(r),distances(t));a.equal(r.children[0].name,'c');});
test('rerooting rejects unknown outgroup',()=>a.throws(()=>A.transformTree(quartet,{action:'outgroup',outgroup:'z'}),/exactly/));
test('strip-lengths removes every length without changing splits',()=>{const t=tree('((a:1,b:2):3,(c:4,d:5):6);'),r=A.transformTree(t,{action:'strip-lengths'});a.ok(!P.newick(r).includes(':'));a.equal(P.robinsonFoulds(t,r),0);});
test('ladderization preserves topology',()=>a.equal(P.robinsonFoulds(quartet,A.transformTree(quartet)),0));
test('tree transformations never mutate input',()=>{const t=tree('(a:1,b:2);'),before=P.newick(t);A.transformTree(t,{action:'strip-lengths'});a.equal(P.newick(t),before);});
test('plot SVG escapes markup-bearing taxon labels',()=>{const svg=A.plotTree(tree("('<script>alert(1)</script>',b);"));a.ok(!svg.includes('<script>'));a.match(svg,/&lt;script&gt;/);});
test('radial plot emits standalone SVG',()=>a.match(A.plotTree(quartet,true),/^<svg xmlns="http:\/\/www.w3.org\/2000\/svg"/));
for(const [id,config] of Object.entries(configs))test(`${id} task dispatch runs its documented example`,()=>{const options=Object.fromEntries(config.options.map(o=>[o.key,o.values?o.values[0][0]:o.value]));const r=P.runTask({program:id,input:config.example,options});a.ok(r.summary);a.ok(Object.keys(r.files).length);for(const [name,output] of Object.entries(r.files)){a.equal(typeof output,'string');a.ok(!output.includes('NaN'),name);}if(r.tree)a.doesNotThrow(()=>P.parseNewick(P.newick(r.tree)));});
test('topology enumeration rejects empty inputs before recursive generation',()=>a.throws(()=>[...A.topologies([])],/unique taxa/));
test('numeric traits reject unsafe magnitudes instead of emitting null results',()=>a.throws(()=>A.parseTable('2 1\na 1e308\nb 0'),/rescale/));
test('contrasts reject numerically unsafe branch units',()=>a.throws(()=>A.independentContrasts(tree('(a:1e308,b:1e308);'),A.parseTable('2 1\na 0\nb 1')),/rescale/));
