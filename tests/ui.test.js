/* DOM integration tests, not a substitute for real-browser compatibility testing. */
const {test} = require('node:test');
const a = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const {JSDOM} = require('jsdom');
const P = require('../analysis');
require('../advanced');
const catalog = require('../programs');
const extras = require('../workflows');
function page({hosted=false}={}) {
 const dom=new JSDOM(fs.readFileSync('index.html','utf8'),{url:hosted?'https://phoenix.example/':'file:///phoenix/index.html',runScripts:'outside-only'});
 const w=dom.window;w.URL.createObjectURL=()=> 'blob:test';w.URL.revokeObjectURL=()=>{};
 const workers=[];
 w.Worker=class {constructor(){workers.push(this);this.terminated=false;}postMessage(task){this.task=task;}terminate(){this.terminated=true;}};
 for(const file of ['analysis.js','advanced.js','app.js','programs.js','workflows.js','suite.js'])w.eval(fs.readFileSync(file,'utf8'));
 const el=id=>w.document.getElementById(id);
 const event=(id,type='input')=>el(id).dispatchEvent(new w.Event(type,{bubbles:true}));
 const selectProgram=id=>{el('programSearch').value=id;event('programSearch');const b=[...el('programList').querySelectorAll('button')].find(b=>b.querySelector('strong').textContent===id);a.ok(b,`program ${id} available`);b.click();};
 return {dom,w,el,event,workers,selectProgram};
}
function ui(name,fn){test(name,()=>{const p=page();try{fn(p);}finally{p.dom.window.close();}});}
ui('UI starts with 35 scoped workflow cards',({el})=>a.equal(el('programList').querySelectorAll('button').length,35));
ui('UI starts with DNA distance workflow',({el})=>a.equal(el('programTitle').textContent,'dnadist'));
ui('UI starts without error text',({el})=>a.equal(el('labError').textContent,''));
ui('UI exposes roadmap only when requested',({el,event})=>{el('availableOnly').checked=false;event('availableOnly','change');a.equal(el('programList').querySelectorAll('button').length,35);});
ui('UI search matches descriptions and categories',({el,event})=>{el('programSearch').value='protein';event('programSearch');a.equal(el('programList').querySelectorAll('button').length,4);});
ui('UI search empty state',({el,event})=>{el('programSearch').value='nonesuch';event('programSearch');a.match(el('programList').textContent,/No matching/);});
ui('UI category filter',({el,event})=>{el('programCategory').value='Trees';event('programCategory','change');a.equal(el('programList').querySelectorAll('button').length,2);});
ui('UI likelihood entry discloses its actual model',({el,selectProgram})=>{selectProgram('dnaml');a.equal(el('labRun').disabled,false);a.match(el('workflowScope').textContent,/JC69/);a.match(el('workflowScope').textContent,/≤5/);});
ui('UI labels all numeric options',({selectProgram,el,w})=>{selectProgram('seqboot');for(const f of el('labOptions').querySelectorAll('input'))a.ok(w.document.querySelector(`label[for="${f.id}"]`));});
ui('UI preserves drafts between programs',({el,selectProgram})=>{el('labInput').value='custom draft';selectProgram('neighbor');selectProgram('dnadist');a.equal(el('labInput').value,'custom draft');});
ui('UI preserves selected option in draft',({el,selectProgram})=>{el('option-model').value='k2p';selectProgram('neighbor');selectProgram('dnadist');a.equal(el('option-model').value,'k2p');});
ui('UI example resets only current input',({el})=>{const initial=el('labInput').value;el('labInput').value='custom';el('labExample').click();a.equal(el('labInput').value,initial);});
for(const program of ['dnadist','protdist','neighbor','seqboot','consense','treedist'])ui(`UI ${program} example runs with default options`,({el,selectProgram})=>{selectProgram(program);el('labRun').click();a.equal(el('labError').textContent,'');a.ok(el('labOutputs').querySelector('details'));});
ui('UI error is visible for invalid input',({el})=>{el('labInput').value='garbage';el('labRun').click();a.ok(el('labError').textContent.length>0);});
ui('UI results invalidate on input change',({el,event})=>{el('labRun').click();a.ok(el('labOutputs').children.length);event('labInput');a.equal(el('labOutputs').children.length,0);});
ui('UI results invalidate on model change',({el,event})=>{el('labRun').click();el('option-model').value='p';event('option-model');a.equal(el('labOutputs').children.length,0);});
ui('UI numeric invalid values do not run',({el,selectProgram})=>{selectProgram('seqboot');el('option-replicates').value='0';el('labRun').click();a.match(el('labError').textContent,/numeric/);});
ui('UI rejects large direct-file jobs without blocking work',({el,selectProgram})=>{selectProgram('seqboot');el('option-replicates').value='101';el('labRun').click();a.match(el('labError').textContent,/hosted/);});
ui('UI main builder produces SVG and exports enabled',({el})=>{el('run').click();a.ok(el('treeArea').querySelector('svg'));a.equal(el('download').disabled,false);});
ui('UI main builder NJ renders correct method label',({el})=>{el('method').value='nj';el('run').click();a.match(el('statMethod').textContent,/unrooted/);});
ui('UI main results invalidate on method change',({el,event})=>{el('run').click();el('method').value='nj';event('method','change');a.equal(el('download').disabled,true);a.equal(el('statSeq').textContent,'—');});
ui('UI invalid main alignment reports error',({el})=>{el('sequences').value='bad';el('run').click();a.ok(el('error').textContent);a.equal(el('download').disabled,true);});
ui('UI malicious sequence names render as text, never markup',({el})=>{el('sequences').value='><img src=x onerror=alert(1)>\nAAAA\n>b\nAAAT';el('run').click();a.equal(el('treeArea').querySelectorAll('img').length,0);a.match(el('treeArea').textContent,/<img/);});
ui('UI consensus tree handles polytomies',({el,selectProgram})=>{selectProgram('consense');el('option-mode').value='strict';el('labRun').click();a.equal(el('labError').textContent,'');a.ok(el('labOutputs').querySelector('svg'));});
ui('UI direct-file mode explicitly discloses synchronous execution',({el})=>a.match(el('workerNotice').textContent,/Direct-file/));
test('hosted UI worker sends structured task and receives outputs',()=>{const p=page({hosted:true});try{p.el('labRun').click();a.equal(p.workers.length,1);const worker=p.workers[0];a.equal(worker.task.program,'dnadist');a.equal(p.el('labCancel').hidden,false);worker.onmessage({data:{ok:true,result:P.runTask(worker.task)}});a.equal(p.el('labRun').disabled,false);a.ok(p.el('labOutputs').querySelector('details'));a.equal(worker.terminated,true);}finally{p.dom.window.close();}});
test('hosted UI cancel terminates worker',()=>{const p=page({hosted:true});try{p.el('labRun').click();p.el('labCancel').click();a.equal(p.workers[0].terminated,true);a.match(p.el('labStatus').textContent,/cancelled/);}finally{p.dom.window.close();}});
test('hosted UI edits cancel stale workers',()=>{const p=page({hosted:true});try{p.el('labRun').click();p.event('labInput');a.equal(p.workers[0].terminated,true);a.equal(p.el('labOutputs').children.length,0);}finally{p.dom.window.close();}});
test('worker script returns structured scientific result',()=>{let message;const context={Phylo:P,importScripts:name=>a.equal(name,'analysis.js'),self:{postMessage:data=>message=data}};vm.runInNewContext(fs.readFileSync('worker.js','utf8'),context);context.self.onmessage({data:{program:'dnadist',input:'>a\nAAAA\n>b\nAAAT'}});a.equal(message.ok,true);a.ok(message.result.files['distances.txt']);});
test('worker script reports errors without fake success',()=>{let message;const context={Phylo:P,importScripts:()=>{},self:{postMessage:data=>message=data}};vm.runInNewContext(fs.readFileSync('worker.js','utf8'),context);context.self.onmessage({data:{program:'__unknown__',input:'x'}});a.equal(message.ok,false);a.match(message.error,/not been implemented/);});

for(const id of Object.keys(extras))ui(`UI ${id} example runs with scoped defaults`,({el,selectProgram})=>{selectProgram(id);el('labRun').click();a.equal(el('labError').textContent,'');a.ok(el('labOutputs').querySelector('details'));});
ui('direct-file mode rejects expensive exact topology searches before blocking',({el,selectProgram})=>{selectProgram('dnapenny');el('labInput').value=Array.from({length:7},(_,i)=>`>t${i}\nACGT`).join('\n');el('labRun').click();a.match(el('labError').textContent,/hosted/);a.equal(el('labOutputs').children.length,0);});
ui('direct-file mode bounds exponential clique problems',({el,selectProgram})=>{selectProgram('clique');el('labInput').value='>a\n'+'0'.repeat(20)+'\n>b\n'+'1'.repeat(20);el('labRun').click();a.match(el('labError').textContent,/hosted/);});
ui('tree editing form exposes and retains a named outgroup',({el,selectProgram})=>{selectProgram('retree');el('option-action').value='outgroup';el('option-outgroup').value='C';el('labRun').click();a.equal(el('labError').textContent,'');a.ok(el('labOutputs').querySelector('svg'));selectProgram('neighbor');selectProgram('retree');a.equal(el('option-outgroup').value,'C');});
test('hosted worker startup error permits retry',()=>{const p=page({hosted:true});try{
 p.el('labRun').click();p.workers[0].onerror();a.equal(p.workers[0].terminated,true);a.match(p.el('labError').textContent,/could not start/);
 p.el('labRun').click();p.workers[1].onmessage({data:{ok:true,result:P.runTask(p.workers[1].task)}});a.ok(p.el('labOutputs').querySelector('details'));
}finally{p.dom.window.close();}});
test('hosted 60-second budget terminates worker and permits retry',()=>{const p=page({hosted:true});try{
 let timeout;p.w.setTimeout=(fn,ms)=>{a.equal(ms,60000);timeout=fn;return 123;};p.w.clearTimeout=()=>{};
 p.el('labRun').click();timeout();a.equal(p.workers[0].terminated,true);a.match(p.el('labStatus').textContent,/60 seconds/);a.equal(p.el('labOutputs').children.length,0);
 p.el('labRun').click();a.equal(p.workers.length,2);a.equal(p.el('labCancel').hidden,false);
}finally{p.dom.window.close();}});
