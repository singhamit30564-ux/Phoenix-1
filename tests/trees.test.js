const {test} = require('node:test');
const a = require('node:assert/strict');
const P = require('../analysis');
const tree=s=>P.parseNewick(s)[0];
const names=['A','B','C','D','E'];
const matrix=[[0,5,9,9,8],[5,0,10,10,9],[9,10,0,8,7],[9,10,8,0,3],[8,9,7,3,0]];
function pathDistances(root) {
 const paths=new Map();
 function walk(n,path) {const next=[...path,n]; if(n.children)n.children.forEach(c=>walk(c,next));else paths.set(n.name,next);}
 walk(root,[]);
 return names.map(x=>names.map(y=>{const xp=paths.get(x),yp=paths.get(y);let i=0;while(i<Math.min(xp.length,yp.length)&&xp[i]===yp[i])i++;return [...xp.slice(i),...yp.slice(i)].reduce((sum,n)=>sum+n.length,0);}));
}
test('NJ reconstructs all patristic distances of additive five-taxon fixture',()=>{const d=pathDistances(P.neighborJoining(names,matrix));d.forEach((r,i)=>r.forEach((v,j)=>a.ok(Math.abs(v-matrix[i][j])<1e-10)));});
test('NJ retains all labels exactly once',()=>a.deepEqual(P.leafNames(P.neighborJoining(names,matrix)).sort(),names));
test('NJ marks arbitrary display root as unrooted',()=>a.equal(P.neighborJoining(names,matrix).unrooted,true));
test('NJ two-taxon limbs each equal half their distance',()=>a.deepEqual(P.neighborJoining(['a','b'],[[0,4],[4,0]]).children.map(n=>n.length),[2,2]));
test('NJ zero distances remain finite',()=>a.ok(!P.newick(P.neighborJoining(['a','b','c'],[[0,0,0],[0,0,0],[0,0,0]])).includes('NaN')));
test('NJ preserves negative limbs for nonadditive input',()=>{const t=P.neighborJoining(['a','b','c'],[[0,1,1],[1,0,5],[1,5,0]]);a.match(P.newick(t),/-1\.500000/);});
test('NJ does not mutate input matrix',()=>{const copy=structuredClone(matrix);P.neighborJoining(names,matrix);a.deepEqual(matrix,copy);});
test('NJ deterministic tie-breaking',()=>a.equal(P.newick(P.neighborJoining(names,matrix)),P.newick(P.neighborJoining(names,matrix))));
test('UPGMA size-weighted average, not unweighted cluster average',()=>{const t=P.upgma(['a','b','c','d'],[[0,2,4,8],[2,0,4,8],[4,4,0,10],[8,8,10,0]]);a.ok(Math.abs(t.height-13/3)<1e-12);});
test('UPGMA two taxa height',()=>a.equal(P.upgma(['a','b'],[[0,4],[4,0]]).height,2));
test('UPGMA zero-distance tree',()=>a.equal(P.upgma(['a','b'],[[0,0],[0,0]]).height,0));
test('UPGMA preserves matrix',()=>{const copy=structuredClone(matrix);P.upgma(names,matrix);a.deepEqual(matrix,copy);});
test('UPGMA emits clock-consistent leaf path lengths',()=>{const t=P.upgma(names,matrix);const total=t.height;function walk(n,p){if(!n.children)a.ok(Math.abs(p-total)<1e-10);else n.children.forEach(c=>walk(c,p+n.height-c.height));}walk(t,0);});
test('analysis accepts NJ method',()=>a.equal(P.analyze('>a\nAAAA\n>b\nAAAT','p','nj').tree.unrooted,true));
test('analysis rejects invalid tree method',()=>a.throws(()=>P.analyze('>a\nAA\n>b\nAA','p','fitch'),/method/));
test('analysis accepts sequential PHYLIP',()=>a.equal(P.analyze('2 4\na AAAA\nb AAAT').sites,4));
test('analysis supports protein Poisson',()=>a.equal(P.analyze('>a\nAAAA\n>b\nAAAR','poisson').model,'poisson'));
for (const [name,text] of [
 ['binary','((a,b),(c,d));'], ['polytomy','(a,b,c,d);'], ['lengths','(a:1,b:2);'],
 ['scientific notation','(a:1e-3,b:2E+1);'], ['negative lengths','(a:-1,b:2);'],
 ['comments','[root](a[comment]:1,b:2);'], ['quoted apostrophe',"('a''s':1,'b species':2);"],
 ['quoted punctuation',"('a,b','c:d');"], ['internal label','((a,b)group,c)root;'],
 ['support label','((a,b)95,c);'], ['whitespace',' ( a : 1 , b : 2 ) ; ']
]) test(`Newick parses ${name}`,()=>a.ok(P.leafNames(tree(text)).length>=2));
test('Newick reads multiple trees',()=>a.equal(P.parseNewick('(a,b);(a,b);').length,2));
test('Newick quote-safe round trip',()=>{const t=tree("('a''s':1,'b species':2);");a.deepEqual(P.parseNewick(P.newick(t))[0],t);});
test('Newick retains internal labels on export',()=>a.match(P.newick(tree('((a,b)group,c)root;')),/group/));
test('Newick serializes exactly one semicolon for nonmetric polytomies',()=>a.equal(P.newick(tree('(a,b,c);')).split(';').length,2));
for (const [name,text,error] of [
 ['empty','',/provide/], ['missing semicolon','(a,b)',/semicolon/], ['unclosed group','(a,b;',/group/],
 ['unary group','(a);',/group/], ['empty leaf','(a,);',/name/], ['duplicate leaves','(a,a);',/unique/],
 ['single leaf','a;',/two/], ['invalid length','(a:hi,b:2);',/length/],
 ['infinite length','(a:1e999,b:2);',/length/], ['missing length','(a:,b:2);',/length/],
 ['unclosed quote',"('a,b);",/quoted/], ['unclosed comment','(a[hi,b);',/comment/],
 ['trailing junk','(a,b);oops',/semicolon/]
]) test(`Newick rejects ${name}`,()=>a.throws(()=>P.parseNewick(text),error));
test('RF identical trees zero',()=>a.equal(P.robinsonFoulds(tree('((a,b),(c,d));'),tree('((a,b),(c,d));')),0));
test('RF conflicting quartet equals two',()=>a.equal(P.robinsonFoulds(tree('((a,b),(c,d));'),tree('((a,c),(b,d));')),2));
test('RF invariant under rerooting for unrooted splits',()=>a.equal(P.robinsonFoulds(tree('((a,b),(c,d));'),tree('(a,(b,(c,d)));')),0));
test('rooted RF distinguishes rerooting',()=>a.ok(P.robinsonFoulds(tree('((a,b),(c,d));'),tree('(a,(b,(c,d)));'),false)>0));
test('RF star against resolved quartet equals one',()=>a.equal(P.robinsonFoulds(tree('(a,b,c,d);'),tree('((a,b),(c,d));')),1));
test('RF ignores lengths',()=>a.equal(P.robinsonFoulds(tree('((a:1,b:2):3,(c,d));'),tree('((a:9,b:8),(c,d));')),0));
test('RF rejects different taxa',()=>a.throws(()=>P.robinsonFoulds(tree('(a,b);'),tree('(a,c);')),/same/));
test('RF symmetric',()=>{const l=tree('((a,b),(c,d));'),r=tree('(a,(b,(c,d)));');a.equal(P.robinsonFoulds(l,r,false),P.robinsonFoulds(r,l,false));});
const forest=P.parseNewick('((a,b),(c,d));((a,b),(c,d));((a,c),(b,d));');
test('majority consensus retains >50% clades',()=>{const c=P.consensus(forest);a.deepEqual([...P.clades(c)].sort(),[JSON.stringify(['a','b']),JSON.stringify(['c','d'])]);});
test('majority consensus reports clade frequencies',()=>a.equal(P.consensus(forest).children[0].support,66.67));
test('strict consensus collapses conflicting clades',()=>a.equal(P.consensus(forest,'strict').children.length,4));
test('exactly 50% is excluded from majority',()=>a.equal(P.consensus(forest.slice(1)).children.length,4));
test('strict identical trees retain all clades',()=>a.equal(P.clades(P.consensus([forest[0],forest[0]],'strict')).size,2));
test('consensus with one tree retains topology',()=>a.equal(P.robinsonFoulds(P.consensus([forest[0]]),forest[0],false),0));
test('consensus preserves all labels',()=>a.deepEqual(P.leafNames(P.consensus(forest)).sort(),['a','b','c','d']));
test('consensus rejects mismatched taxa',()=>a.throws(()=>P.consensus([tree('(a,b);'),tree('(a,c);')]),/same/));
test('consensus rejects invalid mode',()=>a.throws(()=>P.consensus(forest,'extended'),/mode/));
test('consensus rejects empty forest',()=>a.throws(()=>P.consensus([]),/one tree/));
test('consensus handles nested compatible clades',()=>{const t=tree('(((a,b),c),(d,e));');a.equal(P.robinsonFoulds(P.consensus([t,t]),t,false),0);});
