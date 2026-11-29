const {test} = require('node:test');
const a = require('node:assert/strict');
const P = require('../analysis');
const pair = (s='ACGT', t=s) => `>alpha\n${s}\n>beta\n${t}`;
const invalidFasta = [
 ['nontext', null, /text/], ['empty', '', /two/], ['one taxon', '>a\nACGT', /two/],
 ['headerless', 'ACGT\n>b\nACGT', /header/], ['empty header', '>\nAC\n>b\nAC', /name/],
 ['duplicate names', '>a\nAC\n>a\nAC', /unique/], ['first empty', '>a\n>b\nAC', /empty/],
 ['second empty', '>a\nAC\n>b', /empty/], ['unequal length', pair('AC','A'), /equal/],
 ['RNA rejected', pair('ACGU'), /DNA/], ['IUPAC R rejected', pair('ACGR'), /DNA/],
 ['numeric sites', pair('ACG1'), /DNA/], ['punctuation', pair('ACG.'), /DNA/],
 ['unknown alphabet', pair(), /alphabet/, 'rna'], ['over site limit', pair('A'.repeat(100001)), /100000/],
 ['over text limit', 'x'.repeat(2*1024*1024+1), /2 MiB/],
 ['over taxon limit', Array.from({length:101},(_,i)=>`>t${i}\nA`).join('\n'), /100 sequences/]
];
for (const [name,text,error,alphabet] of invalidFasta) test(`FASTA rejects ${name}`,()=>a.throws(()=>P.parseFasta(text,alphabet),error));
for (const [name,text] of [
 ['lowercase',pair('acgt')], ['embedded whitespace',pair('ac gt')], ['CRLF',pair().replace(/\n/g,'\r\n')],
 ['BOM','\uFEFF'+pair()], ['blank lines','\n'+pair()+'\n\n'], ['wrapped sequences','>alpha\nAC\nGT\n>beta\nA\nCGT'],
 ['all missing',pair('N?-N')]
]) test(`FASTA accepts ${name}`,()=>a.equal(P.parseFasta(text).length,2));
test('FASTA preserves names with apostrophes and spaces',()=>a.equal(P.parseFasta(">a's species\nAC\n>b\nAC")[0].name,"a's species"));
test('FASTA protein accepts all standard residues',()=>a.equal(P.parseFasta(pair('ACDEFGHIKLMNPQRSTVWY'),'protein')[0].sequence.length,20));
test('FASTA protein accepts declared missing residues',()=>a.equal(P.parseFasta(pair('XBZJ?-'),'protein')[0].sequence,'XBZJ?-'));
test('FASTA protein rejects stop codon',()=>a.throws(()=>P.parseFasta(pair('AA*'),'protein'),/protein/));
test('FASTA round trip',()=>{const r=P.parseFasta(pair());a.deepEqual(P.parseFasta(P.fasta(r)),r);});
for (const [name,text,expected] of [
 ['relaxed','2 4\na ACGT\nb AGGT',['a','b']],
 ['strict ten-column','2 4\nalpha     ACGT\nbeta      AGGT',['alpha','beta']],
 ['wrapped sequential','2 4\na AC\nGT\nb AG\nGT',['a','b']],
 ['lowercase','2 4\na acgt\nb aggt',['a','b']],
 ['BOM','\uFEFF2 4\na ACGT\nb AGGT',['a','b']]
]) test(`PHYLIP accepts ${name}`,()=>a.deepEqual(P.parsePhylip(text).map(r=>r.name),expected));
for (const [name,text,error] of [
 ['bad header','2 four\na AC\nb AC',/header/], ['too few taxa','1 4\na ACGT',/dimensions/],
 ['zero sites','2 0\na A\nb A',/dimensions/], ['oversized taxa','101 4',/dimensions/],
 ['oversized sites','2 100001',/dimensions/], ['missing row','2 4\na ACGT',/incomplete/],
 ['short row','2 4\na AC\nb AC',/Interleaved|length/], ['long row','2 4\na ACGTA\nb ACGT',/length/],
 ['extra row','2 4\na ACGT\nb ACGT\nc ACGT',/trailing/],
 ['duplicate row','2 4\na ACGT\na ACGT',/unique/], ['invalid DNA','2 4\na ACGX\nb ACGT',/DNA/],
 ['interleaved','2 4\na AC\nb AC\nGT\nGT',/Interleaved/]
]) test(`PHYLIP rejects ${name}`,()=>a.throws(()=>P.parsePhylip(text),error));
test('alignment autodetects FASTA',()=>a.equal(P.parseAlignment(pair())[0].name,'alpha'));
test('alignment autodetects PHYLIP',()=>a.equal(P.parseAlignment('2 4\na ACGT\nb ACGT')[0].name,'a'));
const matrix='3\na 0 1 2\nb 1 0 3\nc 2 3 0';
test('matrix parses known full square fixture',()=>a.deepEqual(P.parseMatrix(matrix),{names:['a','b','c'],matrix:[[0,1,2],[1,0,3],[2,3,0]]}));
test('matrix round trip preserves distances',()=>{const r=P.parseMatrix(matrix);a.deepEqual(P.parseMatrix(P.formatMatrix(r.names,r.matrix)),r);});
for (const [name,text,error] of [
 ['missing count','a 0 1\nb 1 0',/count/], ['wrong row count','3\na 0 1\nb 1 0',/row count/],
 ['triangular','2\na 0\nb 1 0',/square/], ['NaN','2\na 0 NaN\nb NaN 0',/finite/],
 ['infinity','2\na 0 Infinity\nb Infinity 0',/finite/], ['negative','2\na 0 -1\nb -1 0',/nonnegative/],
 ['asymmetry','2\na 0 1\nb 2 0',/symmetric/], ['nonzero diagonal','2\na 1 2\nb 2 0',/diagonal/],
 ['duplicate names','2\na 0 1\na 1 0',/unique/]
]) test(`matrix rejects ${name}`,()=>a.throws(()=>P.parseMatrix(text),error));
test('matrix export rejects whitespace names without silently renaming',()=>a.throws(()=>P.formatMatrix(['a a','b'],[[0,1],[1,0]]),/whitespace/));
test('matrix validation rejects non-square API array',()=>a.throws(()=>P.validateMatrix(['a','b'],[[0],[0]]),/square/));
test('matrix validation accepts tiny symmetry tolerance',()=>a.doesNotThrow(()=>P.validateMatrix(['a','b'],[[0,1],[1+1e-10,0]])));
