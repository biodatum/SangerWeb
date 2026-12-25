const fs=require('fs');eval(fs.readFileSync(__dirname+'/core.js','utf8')+';globalThis.L={parseAB1,revcomp,mottTrim,assemble,consensusColumn,parsePHD}');
// assembly on simulated overlapping reads incl. reverse strand, one indel and one error
let s=7;const rnd=()=>(s=(s*16807)%2147483647)/2147483647;
const truth=Array.from({length:900},()=>'ACGT'[rnd()*4|0]);
const mk=(seq,q=40)=>({seq,qual:seq.map(()=>q),peaks:seq.map((_,i)=>i*10+5),trace:{A:[0],C:[0],G:[0],T:[0]},trim:[0,seq.length]});
const comp={A:'T',T:'A',G:'C',C:'G'};
const r1=truth.slice(0,600),r2=truth.slice(300).reverse().map(b=>comp[b]),r3=truth.slice(200,750);
r1.splice(450,1);r1[0]=r1[0];r3.splice(150,0,'A');r3.qual=1;
const reads=[mk(r1),mk(r2),mk(r3)];
for(const ref of [null,truth.slice(50,850).join('')]){
 const a=L.assemble(reads,ref);
 const cons=Array.from({length:a.cols},(_,c)=>L.consensusColumn(a.rows.map(r=>r.cells[c])).b).filter(b=>b!=='-').join('');
 console.log(ref?'ref':'denovo','exact',cons===truth.join('')||cons===truth.slice().reverse().map(b=>comp[b]).join(''),cons.length,a.rows.map(r=>r.flip),a.failed,a.rows.every(r=>r.cells.length===a.cols));
}

// fail the run (and CI) if the assembly is not reproduced exactly
for(const ref of [null,truth.slice(50,850).join('')]){
 const a=L.assemble(reads,ref);
 const cons=Array.from({length:a.cols},(_,c)=>L.consensusColumn(a.rows.map(r=>r.cells[c])).b).filter(b=>b!=='-').join('');
 require('assert').ok(cons===truth.join('')||cons===truth.slice().reverse().map(b=>comp[b]).join(''),'consensus differs from truth');
 require('assert').strictEqual(a.failed.length,0,'a read was not placed');
}
