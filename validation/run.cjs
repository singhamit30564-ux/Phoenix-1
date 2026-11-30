/* Reproducible, development-only evidence ledger. No native runtime dependency. */
const fs=require('node:fs');
const {cases}=require('./scientific-cases.cjs');
const {evaluate}=require('./evaluate.cjs');
const results=cases.map(evaluate);
fs.writeFileSync('docs/audit/validation-results.json',JSON.stringify({schema:1,results},null,2)+'\n');
console.log(`${results.filter(r=>r.verdict==='pass').length}/${results.length} independent references pass`);
if(results.some(r=>r.verdict!=='pass'))process.exitCode=1;
