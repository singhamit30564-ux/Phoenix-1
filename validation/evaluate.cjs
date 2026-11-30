const assert=require('node:assert/strict');
function compare(actual,expected,tolerance,path='result') {
  if(typeof expected==='number') {
    assert.ok(Number.isFinite(actual),`${path}: nonfinite actual ${actual}`);
    assert.ok(Math.abs(actual-expected)<=tolerance*Math.max(1,Math.abs(expected)),`${path}: actual ${actual}, expected ${expected}, tolerance ${tolerance}`);
  } else if(Array.isArray(expected)) {
    assert.ok(Array.isArray(actual),`${path}: expected array`);assert.equal(actual.length,expected.length,path);
    expected.forEach((v,i)=>compare(actual[i],v,tolerance,`${path}[${i}]`));
  } else if(expected&&typeof expected==='object') {
    for(const [key,value] of Object.entries(expected))compare(actual?.[key],value,tolerance,`${path}.${key}`);
  } else assert.equal(actual,expected,path);
}
function evaluate(c) {
  const actual=c.actual();let verdict='pass',error;
  try{compare(actual,c.expected,c.tolerance);}catch(e){verdict='fail';error=e.message;}
  return {id:c.id,definition:c.definition,input:c.input,derivation:c.derivation,expected:c.expected,actual,tolerance:{type:'absolute plus relative: tol × max(1, |expected|)',value:c.tolerance},verdict,...(error?{error}:{}),establishes:c.establishes,doesNotEstablish:c.doesNotEstablish};
}
module.exports={compare,evaluate};
