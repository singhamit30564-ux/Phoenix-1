const {test} = require('node:test');
const a = require('node:assert/strict');
const P = require('../analysis');
const records=P.parseFasta('>a\nACGTACGT\n>b\nTGCATGCA');
test('seeded RNG exact first xorshift32 value',()=>a.equal(P.random(1)(),270369/4294967296));
test('seeded RNG deterministic',()=>{const x=P.random(42),y=P.random(42);a.deepEqual(Array.from({length:100},x),Array.from({length:100},y));});
test('RNG values are bounded [0,1)',()=>{const r=P.random(4294967295);for(let i=0;i<1000;i++){const x=r();a.ok(x>=0&&x<1);}});
for(const seed of [0,-1,1.2,4294967296,NaN,'1']) test(`rejects invalid RNG seed ${String(seed)}`,()=>a.throws(()=>P.random(seed),/Seed/));
test('bootstrap count and alignment dimensions',()=>{const r=P.resample(records,{replicates:7,seed:42});a.equal(r.length,7);r.forEach(ds=>{a.equal(ds.length,2);ds.forEach(s=>a.equal(s.sequence.length,8));});});
test('bootstrap reproducible with same seed',()=>a.deepEqual(P.resample(records,{seed:42}),P.resample(records,{seed:42})));
test('bootstrap differs with different seeds',()=>a.notDeepEqual(P.resample(records,{seed:1}),P.resample(records,{seed:2})));
test('bootstrap samples shared columns across taxa',()=>{const complement={A:'T',C:'G',G:'C',T:'A'};for(const ds of P.resample(records,{replicates:12,seed:9}))a.equal([...ds[0].sequence].map(c=>complement[c]).join(''),ds[1].sequence);});
test('resampling does not mutate original alignment',()=>{const before=structuredClone(records);P.resample(records);a.deepEqual(records,before);});
test('jackknife retained size uses floor',()=>a.equal(P.resample(records,{mode:'jackknife',fraction:.4,replicates:1})[0][0].sequence.length,3));
test('jackknife full fraction preserves alignment',()=>a.deepEqual(P.resample(records,{mode:'jackknife',fraction:1,replicates:1})[0],records));
test('jackknife retains at least one site',()=>a.equal(P.resample(records,{mode:'jackknife',fraction:.01,replicates:1})[0][0].sequence.length,1));
test('jackknife never selects a column twice',()=>{const protein=P.parseFasta('>a\nACDEFGHI\n>b\nKLMNPQRS','protein');for(const r of P.resample(protein,{mode:'jackknife',alphabet:'protein',replicates:30}))a.equal(new Set(r[0].sequence).size,4);});
test('jackknife preserves original site order',()=>{const source='ACDEFGHI',r=P.parseFasta(`>a\n${source}\n>b\nKLMNPQRS`,'protein');for(const ds of P.resample(r,{alphabet:'protein',mode:'jackknife',replicates:20})){const indices=[...ds[0].sequence].map(c=>source.indexOf(c));a.deepEqual(indices,[...indices].sort((a,b)=>a-b));}});
for(const [name,options,error] of [
 ['zero replicates',{replicates:0},/Replicates/],['too many replicates',{replicates:1001},/Replicates/],
 ['fractional replicates',{replicates:1.5},/Replicates/],['unknown mode',{mode:'permute'},/mode/],
 ['zero fraction',{fraction:0},/fraction/],['large fraction',{fraction:1.1},/fraction/],['NaN fraction',{fraction:NaN},/fraction/]
])test(`resampling rejects ${name}`,()=>a.throws(()=>P.resample(records,options),error));
test('resampling enforces aggregate output bound',()=>a.throws(()=>P.resample(P.parseFasta('>a\n'+'A'.repeat(3000)+'\n>b\n'+'A'.repeat(3000)),{replicates:1000}),/5 million/));
