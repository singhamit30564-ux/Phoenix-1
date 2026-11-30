const {test}=require('node:test');
const {cases}=require('../validation/scientific-cases.cjs');
const {compare}=require('../validation/evaluate.cjs');
for(const c of cases)test(`independent scientific reference ${c.id}`,()=>compare(c.actual(),c.expected,c.tolerance));
