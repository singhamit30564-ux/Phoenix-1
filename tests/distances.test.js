const {test} = require('node:test');
const a = require('node:assert/strict');
const P = require('../analysis');
const near=(actual,expected)=>a.ok(Math.abs(actual-expected)<1e-10,`${actual} != ${expected}`);
for (const model of ['p','jc','k2p','protein-p','poisson']) {
 test(`${model} identical sequences have zero distance`,()=>a.equal(P.distance('ACGT','ACGT',model),0));
 test(`${model} pairwise distance is symmetric`,()=>near(P.distance('ACGTACGT','ACGTACGA',model),P.distance('ACGTACGA','ACGTACGT',model)));
 test(`${model} excludes gaps and question marks pairwise`,()=>near(P.distance('ACGT?-','ACGAAC',model),P.distance('ACGT','ACGA',model)));
}
for (const [name,left,right,expected] of [
 ['one mismatch','AAAA','AAAT',.25], ['all different','AAAA','TTTT',1],
 ['DNA N deletion','ACGN','ATGA',1/3], ['gap deletion','A-GT','ATGA',1/3],
 ['question deletion','A?GT','ATGA',1/3], ['one comparable site','AN--','TN??',1],
 ['transitions','AGCT','GATC',1], ['transversions','AAAA','CCCC',1]
]) test(`p-distance fixture: ${name}`,()=>near(P.distance(left,right,'p'),expected));
test('Jukes–Cantor analytical fixture p=.25',()=>near(P.distance('AAAA','AAAT','jc'),-.75*Math.log(2/3)));
test('Jukes–Cantor analytical fixture p=.5',()=>near(P.distance('AAAA','AATT','jc'),-.75*Math.log(1/3)));
test('Jukes–Cantor rejects exact saturation',()=>a.throws(()=>P.distance('AAAA','ATTT','jc'),/undefined/));
test('Jukes–Cantor rejects beyond saturation',()=>a.throws(()=>P.distance('AAAA','TTTT','jc'),/undefined/));
test('Kimura transitions-only analytical fixture',()=>near(P.distance('AAAAAAAA','GAAAAAAA','k2p'),-.5*Math.log(.75)));
test('Kimura transversions-only analytical fixture',()=>near(P.distance('AAAAAAAA','CAAAAAAA','k2p'),-.5*Math.log(.875)-.25*Math.log(.75)));
test('Kimura mixed analytical fixture',()=>near(P.distance('AAAAAAAA','GCAAAAAA','k2p'),-.5*Math.log(.625)-.25*Math.log(.75)));
test('Kimura rejects transition saturation',()=>a.throws(()=>P.distance('AAAA','GGAA','k2p'),/undefined/));
test('Kimura rejects transversion saturation',()=>a.throws(()=>P.distance('AAAA','CCAA','k2p'),/undefined/));
test('Poisson analytical fixture p=.25',()=>near(P.distance('AAAA','AAAR','poisson'),-Math.log(.75)));
test('Poisson excludes ambiguous amino acids',()=>near(P.distance('ACDEFXBZJ?-','ACDEYAAAAAA','poisson'),-Math.log(.8)));
test('protein p-distance treats N as an amino acid',()=>a.equal(P.distance('NNNN','NAAA','protein-p'),.75));
test('Poisson rejects p=1',()=>a.throws(()=>P.distance('AAAA','RRRR','poisson'),/undefined/));
for (const [name,left,right,model,error] of [
 ['unknown model','AA','AA','wag',/model/], ['unequal lengths','AA','A','p',/equal/],
 ['empty sequences','','','p',/nonempty/], ['nontext',null,'AA','p',/nonempty/],
 ['all DNA missing','NN--','??NN','jc',/comparable/], ['all protein missing','XX--','??BB','poisson',/comparable/],
 ['invalid DNA symbol','AX','AA','p',/character/], ['invalid protein symbol','A*','AA','poisson',/character/]
]) test(`distance rejects ${name}`,()=>a.throws(()=>P.distance(left,right,model),error));
test('distance matrix analytical fixture',()=>a.deepEqual(P.distanceMatrix(P.parseFasta('>a\nAAAA\n>b\nAAAT\n>c\nAATT')),[[0,.25,.5],[.25,0,.25],[.5,.25,0]]));
test('distance matrix is symmetric with zero diagonal',()=>{const m=P.distanceMatrix(P.parseFasta('>a\nACGT\n>b\nACGA\n>c\nACGG'),'jc');m.forEach((row,i)=>row.forEach((v,j)=>a.equal(v,m[j][i])));a.deepEqual(m.map((r,i)=>r[i]),[0,0,0]);});
test('distance matrix rejects unknown model even for identical records',()=>a.throws(()=>P.distanceMatrix(P.parseFasta('>a\nAA\n>b\nAA'),'nope'),/model/));
