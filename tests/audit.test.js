const {test}=require('node:test');
const assert=require('node:assert/strict');
const P=require('../analysis');
const A=require('../advanced');
const tree=s=>P.parseNewick(s)[0];
test('DNACOMP objective and exported report are compatible counts, not changes',()=>{
 const result=P.runTask({program:'dnacomp',input:'>a\nAAA\n>b\nAAC\n>c\nCCA\n>d\nCCC',options:{}});
 const report=JSON.parse(result.files['report.json']);
 assert.deepEqual(report.objective,{metric:'compatibleSites',direction:'maximize',value:2});
 assert.equal(report.compatible,2);assert.equal(report.totalSites,3);assert.equal(report.parsimonyChanges,4);
 assert.match(result.summary,/2\/3 compatible sites \(maximize\)/);assert.match(result.summary,/diagnostic/);
});
test('unrooted quartet NNI reaches exactly the other two splits',()=>{
 const input=tree('((a:1,c:1):2,(b:1,d:1):3);'),neighbors=A.nniNeighbors(input);
 assert.equal(neighbors.length,2);
 assert.equal(new Set(neighbors.map(t=>JSON.stringify([...P.clades(t,true)]))).size,2);
 for(const n of neighbors){assert.equal(P.robinsonFoulds(input,n,true),2);assert.equal(P.leafNames(n).length,4);assert.ok(!P.newick(n).includes(':'));}
});
test('five-taxon unrooted binary NNI has four unique neighbors',()=>{
 const input=tree('((a,b),(c,(d,e)));'),ns=A.nniNeighbors(input);
 assert.equal(ns.length,4);assert.equal(new Set(ns.map(t=>JSON.stringify([...P.clades(t,true)].sort()))).size,4);
 for(const n of ns)assert.equal(P.robinsonFoulds(input,n,true),2);
});
test('rooted NNI retains root-sensitive alternatives',()=>{
 const ns=A.nniNeighbors(tree('((a,b),c);'),{rooted:true});
 assert.ok(ns.length>=2);for(const n of ns)assert.deepEqual(P.leafNames(n).sort(),['a','b','c']);
});
test('MOVE best NNI exports output score and no inherited edge metadata',()=>{
 const r=P.runTask({program:'move',input:JSON.stringify({tree:'((a:1,c:1):2,(b:1,d:1):3);',data:'>a\n0\n>b\n0\n>c\n1\n>d\n1'}),options:{action:'best-nni'}});
 const j=JSON.parse(r.files['report.json']);assert.equal(j.input.score,2);assert.equal(j.output.score,1);assert.equal(j.objective.value,1);
 assert.match(r.summary,/output score 1/);assert.ok(!r.files['tree.nwk'].includes(':'));
});
test('protein N-W path cannot shortcut through merged serine families',()=>{
 assert.equal(A.parsimonyScore(tree('(a,b);'),[{name:'a',sequence:'N'},{name:'b',sequence:'W'}],{alphabet:'protein',model:'genetic'}).score,3);
});
test('large JC star scales each child product',()=>{
 const records=Array.from({length:100},(_,i)=>({name:`t${i}`,sequence:'ACGT'[i%4]}));
 const t={children:records.map(r=>({name:r.name,length:1e-10}))};
 const q=-Math.expm1(-4e-10/3)/4,p=1-3*q;
 const expected=25*Math.log(p)+75*Math.log(q);
 assert.ok(Math.abs(A.logLikelihood(t,records)-expected)<1e-9);
});
test('tiny positive Newick branches roundtrip without changing likelihood',()=>{
 const t=tree('(a:1e-20,b:1e-20);'),records=P.parseFasta('>a\nA\n>b\nC');
 const restored=tree(P.newick(t));assert.equal(restored.children[0].length,1e-20);assert.equal(A.logLikelihood(t,records),A.logLikelihood(restored,records));
});
test('matrix export preserves tiny nonzero distances',()=>{
 const text=P.formatMatrix(['a','b'],[[0,1e-20],[1e-20,0]]);assert.match(text,/1e-20/);
});
test('Brownian unsafe branch units reject instead of nonfinite JSON',()=>{
 assert.throws(()=>A.brownianLikelihood(tree('(a:1e308,b:1e308);'),A.parseTable('2 1\na 0\nb 1')),/rescale/);
});
