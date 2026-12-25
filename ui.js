/*
Copyright (C) 2026 Sergio Vargas, Biodatum (biodatum.io)
SPDX-License-Identifier: GPL-3.0-or-later
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General
Public License as published by the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. It is distributed WITHOUT ANY WARRANTY. See the file LICENSE.
*/
(()=>{
const $=id=>document.getElementById(id), view=$('view'), cv=$('cv'), g=cv.getContext('2d');
const RH=26,TH=96,HD=84; let W=16,P={},drag=null;
const COL={}, L=0;
function palette(){const s=getComputedStyle(document.documentElement),v=n=>s.getPropertyValue(n).trim();
  P={bg:v('--panel'),text:v('--text'),muted:v('--muted'),line:v('--line'),accent:v('--accent'),warn:v('--warn'),sel:v('--sel'),edit:v('--edit'),trim:v('--trim')};
  for(const b of 'ACGT') COL[b]=v('--'+b);}
let reads=[],ref=null,asm=null,over=[],sel=null,history=[],future=[],hits=[],dirty=false,highlight=false,sites=null,flipped=new Set(),contigs=[],current=-1;
const say=m=>$('status').textContent=m;

function setTrim(){const c=+$('cut').value||0.05; for(const r of reads) if(!r.manual) r.trim=r.hasQual?mottTrim(r.qual,c):[0,r.seq.length];}
function build(){
  setTrim();
  let todo=reads.filter(r=>r.trim[1]-r.trim[0]>=20), useRef=ref;
  const lost=reads.filter(r=>!todo.includes(r)).map(r=>r.name+' (too short after trimming)');
  contigs=[];
  while(todo.length){
    const a=assemble(todo.map(r=>r.hasQual?r:{...r,qual:r.qual.map(()=>20)}),useRef);
    useRef=null; if(!a.rows.length) continue;
    for(const row of a.rows) prepare(row,todo[row.k],row.flip);
    addOverhangs(a);
    contigs.push({asm:a,over:Array(a.cols).fill(null),history:[],future:[]});
    todo=a.failed.map(k=>todo[k]);
  }
  const keepMarks=highlight; clearHits(); current=-1; dirty=true; if(!contigs.length){asm=null;return say('Nothing left after trimming.');}
  $('empty').hidden=true;
  contigs.forEach((_,k)=>{openContig(k);const key=asm.rows.map(r=>r.name).sort().join('|');if(flipped.has(key)){flipped.delete(key);flipContig();}});
  openContig(0); if(keepMarks) search();
  say(`${contigs.length} contig(s) from ${reads.length-lost.length} read(s).`+(lost.length?' Left out: '+lost.join(', '):''));
}
function prepare(row,r,flip){
  row.src=r; row.name=r.name; row.flip=flip; row.view=flip?revcomp(r):r;
  row.max=1; for(const b of 'ACGT') for(const v of row.view.trace[b]) if(v>row.max) row.max=v;
  const all=row.view.peaks.map(p=>Math.max(...[...'ACGT'].map(b=>row.view.trace[b][p]||0))).sort((x,y)=>x-y);
  row.scale=all[Math.floor(all.length*.95)]||row.max;
}
// a project holds the reads with their traces plus the assembly exactly as it is on screen
function saveProject(){
  if(!asm) return say('Nothing to save yet.'); stash();
  save('project.swproj',JSON.stringify({format:'SangerWeb project',version:1,reads,ref,primers:$('primers').value,highlight,enzymes:chosen,flipped:[...flipped],current,
    contigs:contigs.map(c=>({cols:c.asm.cols,ref:c.asm.ref||null,over:c.over,rows:c.asm.rows.map(r=>({name:r.name,flip:r.flip,cells:r.cells}))}))}));
  dirty=false; say('Project saved.');
}
function openProject(text){
  const p=JSON.parse(text);
  if(!['SangerWeb project','SangerDesk project'].includes(p.format)||p.version!==1) throw new Error('not a SangerWeb project (version 1)');
  const byName=new Map(p.reads.map(r=>[r.name,r]));
  const next=p.contigs.map(c=>({over:c.over,history:[],future:[],asm:{cols:c.cols,ref:c.ref,failed:[],rows:c.rows.map(x=>{
    const r=byName.get(x.name); if(!r) throw new Error('read missing: '+x.name);
    const row={cells:x.cells}; prepare(row,r,x.flip); return row;})}}));
  if(!next.length) throw new Error('empty project');
  reads=p.reads; ref=p.ref; contigs=next; flipped=new Set(p.flipped); $('primers').value=p.primers||'';
  chosen.length=0; chosen.push(...(p.enzymes||[])); renderChips();
  clearHits(); clearSites(); highlight=false; current=-1; $('empty').hidden=true;
  openContig(Math.min(p.current||0,next.length-1)); if(p.highlight) search(); dirty=false; say('Project opened.');
}
function stash(){if(contigs[current]) Object.assign(contigs[current],{asm,over,history,future});}
function openContig(i){
  const moved=i!==current; stash(); current=i; ({asm,over,history,future}=contigs[i]); if(moved&&sites) $('sites').textContent=''; sel=null; hidePop(); view.scrollLeft=0; view.scrollTop=0; setSize();
  const bar=$('tabs'); bar.textContent=''; bar.hidden=contigs.length<2;
  contigs.forEach((c,k)=>{const t=document.createElement('button'),names=c.asm.rows.map(r=>r.name);
    t.textContent=`Contig ${k+1} (${names.length})`; t.title=names.join('\n'); if(k===i)t.className='on'; t.onclick=()=>openContig(k); bar.append(t);});
  draw();
}
const rebuild=()=>{if(!reads.length) return; stash(); if(contigs.some(c=>c.history.length)&&!confirm('Re-assembling discards your edits. Continue?')) return; build();};
const cons=c=>!live(c).length?{b:'-',q:0}:over[c]!=null?{b:over[c],q:90,edited:true}:consensusColumn(asm.rows.map(r=>r.cells[c]));
function problem(c){
  const k=cons(c); if(k.edited||!live(c).length) return false;
  if(k.conflict||k.q<20) return true;
  const bases=new Set(live(c).map(x=>x.b));
  if(!bases.size) return false;
  return bases.size>1||(!!asm.ref&&!!asm.ref[c]&&asm.ref[c]!==k.b);
}
const live=c=>asm.rows.map(r=>r.cells[c]).filter(x=>x&&!x.t);
// secondary peak at least 35 % of the main one: possible heterozygote
function mixed(row,i){const p=row.view.peaks[i],v=[...'ACGT'].map(b=>row.view.trace[b][p]||0).sort((a,b)=>b-a);return v[0]>0&&v[1]/v[0]>.35;}

const rowY=n=>HD+n*(RH+TH);
function draw(){
  const w=view.clientWidth,h=view.clientHeight,d=devicePixelRatio||1;
  cv.width=w*d;cv.height=h*d;cv.style.width=w+'px';cv.style.height=h+'px';g.setTransform(d,0,0,d,0,0);
  g.clearRect(0,0,w,h); drawMap(); if(!asm) return;
  const sx=view.scrollLeft,sy=view.scrollTop, first=Math.max(0,Math.floor(sx/W)-1), last=Math.min(asm.cols,first+Math.ceil(w/W)+3);
  const X=c=>c*W-sx;
  g.textAlign='center';g.textBaseline='middle';
  const font=()=>g.font=`600 ${Math.min(14,W-2)}px ui-monospace,Menlo,Consolas,monospace`;
  const cell=(c,y,x)=>{
    if(x.edited){g.fillStyle=P.edit;g.fillRect(X(c),y+3,W-1,RH-7);}
    font();g.fillStyle=x.t?P.trim:(COL[x.b]||P.accent);
    if(W>=8) g.fillText(x.b,X(c)+W/2,y+RH/2-1); else g.fillRect(X(c),y+8,Math.max(1,W-1),9);
    if(!x.t&&x.q!=null){g.globalAlpha=x.q>=30?.9:x.q>=20?.45:1;g.fillStyle=x.q>=20?P.accent:P.warn;g.fillRect(X(c)+1,y+RH-4,W-3,2);g.globalAlpha=1;}
  };
  asm.rows.forEach((row,n)=>{
    const y=rowY(n)-sy; if(y>h||y+RH+TH<0) return;
    g.fillStyle=P.line;g.fillRect(0,y+RH+TH-1,w,1);
    const range=drag&&drag.row===n?drag:sel&&sel.row===n?sel:null;
    for(const hit of hits) if(hit.contig===current&&hit.row===n){const cs=columns(row,hit);if(cs){const x0=X(cs[0]),wd=(cs[1]-cs[0]+1)*W-1;g.fillStyle='#f59e0b55';g.fillRect(x0,y+2,wd,RH-6);g.strokeStyle='#f59e0b';g.lineWidth=1.5;g.strokeRect(x0,y+2,wd,RH-6);}}
    if(range){const a=Math.min(range.col,range.end),b=Math.max(range.col,range.end);g.fillStyle=P.sel;g.fillRect(X(a),y,(b-a+1)*W,RH+TH-1);}
    for(let c=first;c<last;c++){const x=row.cells[c]; if(!x) continue; cell(c,y,x);
      if(!x.t&&x.i>=0&&mixed(row,x.i)){g.fillStyle='#f59e0b';g.beginPath();g.arc(X(c)+W/2,y+1.5,2,0,7);g.fill();}}
    const a=[];
    for(let c=Math.max(0,first-8);c<Math.min(asm.cols,last+8);c++){const x=row.cells[c]; if(x&&x.i>=0) a.push([row.view.peaks[x.i],X(c)+W/2,x.t]);}
    if(a.length>1){
      const base=y+RH+TH-6, gain=+$('gain').value*(TH-12)/1.5/row.scale;
      g.save();g.beginPath();g.rect(0,y+RH,w,TH);g.clip();
      for(const trimmed of [true,false]) for(const b of 'ACGT'){
        const t=row.view.trace[b];g.strokeStyle=trimmed?P.trim:COL[b];g.lineWidth=trimmed?1:1.4;g.globalAlpha=trimmed?.55:1;g.beginPath();
        for(let k=0;k+1<a.length;k++){const [p0,x0,t0]=a[k],[p1,x1,t1]=a[k+1]; if(!!(t0||t1)!==trimmed) continue;
          for(let p=p0;p<=p1;p++){const px=x0+(x1-x0)*(p-p0)/((p1-p0)||1), py=base-(t[p]||0)*gain;
            p===p0?g.moveTo(px,py):g.lineTo(px,py);}}
        g.stroke();
      }
      g.restore();g.globalAlpha=1;
    }
  });
  // sticky header: ruler, reference, consensus
  g.fillStyle=P.bg;g.fillRect(0,0,w,HD);g.fillStyle=P.line;g.fillRect(0,HD-1,w,1);
  for(let c=first;c<last;c++){
    if(c%10===9){g.font='11px "Inter Variable",system-ui';g.fillStyle=P.muted;g.fillText(c+1,X(c)+W/2,12);}
    if(asm.ref&&asm.ref[c]) cell(c,24,{b:asm.ref[c]});
    const k=cons(c); if(live(c).length||k.edited) cell(c,52,k);
    if(problem(c)){g.fillStyle=P.warn;g.fillRect(X(c),HD-4,W-1,3);}
  }
  if(sites){const k=consensusText();
    for(const e of sites) for(const h of findSites(k.seq,e)){const x0=X(k.col[h.from]),x1=X(k.col[h.to])+W-1;if(x1<0||x0>w)continue;
      g.fillStyle='#8b5cf633';g.fillRect(x0,54,x1-x0,RH-6);g.fillStyle='#8b5cf6';g.fillRect(x0,54,x1-x0,2);
      const cx=h.cut<k.col.length?X(k.col[h.cut]):x1;g.fillRect(cx-1,48,2,RH);
      g.font='11px "Inter Variable",system-ui';g.textAlign='left';g.fillText(e.name,x0,44);g.textAlign='center';}}
  if(sel){const y=sel.row<0?52:rowY(sel.row)-sy, a=Math.min(sel.col,sel.end),b=Math.max(sel.col,sel.end);
    if(sel.row<0||y>=HD-RH){g.strokeStyle=P.accent;g.lineWidth=2;g.strokeRect(X(a),y+2,(b-a+1)*W-1,RH-6);}}
  drawNames();
}
// name cards float over the left column so they follow vertical scrolling
function drawNames(){
  const box=$('names'); if(!asm){box.textContent='';return;}
  box.textContent='';
  const add=(top,title,sub)=>{const e=document.createElement('div');e.className='name';e.style.top=top+'px';
    const a=document.createElement('b');a.textContent=title;a.title=title;const s=document.createElement('span');s.textContent=sub;e.append(a,s);box.append(e);};
  asm.rows.forEach((row,n)=>{const kept=row.cells.filter(c=>c&&!c.t&&c.i>=0);
    const q=kept.length?Math.round(kept.reduce((s,c)=>s+row.view.qual[c.i],0)/kept.length):0;
    add(rowY(n)-view.scrollTop+6,row.name,`${row.flip?'Reverse':'Forward'} · ${kept.length} bp · Q${q}`);});
  const head=document.createElement('div');head.className='namehead';
  head.innerHTML=(asm.ref?'<i style="top:30px">Reference</i>':'')+'<i style="top:58px"><b>Consensus</b></i>';box.append(head);
}
function drawMap(){
  const m=$('map'),x=m.getContext('2d'),w=m.clientWidth,h=m.clientHeight,d=devicePixelRatio||1;
  m.width=w*d;m.height=h*d;x.setTransform(d,0,0,d,0,0); if(!asm) return;
  const k=w/asm.cols, n=asm.rows.length, rh=Math.max(2,Math.min(6,(h-8)/n-2));
  asm.rows.forEach((row,r)=>row.cells.forEach((c,i)=>{if(c){x.fillStyle=c.t?P.line:P.accent;x.fillRect(i*k,2+r*(rh+2),k+.6,rh);}}));
  x.fillStyle=P.warn;for(let c=0;c<asm.cols;c++) if(problem(c)) x.fillRect(c*k,h-5,Math.max(1,k),4);
  x.strokeStyle=P.text;x.lineWidth=1.5;x.strokeRect(view.scrollLeft/W*k+1,1,Math.min(w-2,view.clientWidth/W*k),h-2);
}
function info(){
  if(!sel) return;
  const n=Math.abs(sel.end-sel.col)+1;
  if(n>1) return say(`${n} positions selected. Del trims to the nearer end, Esc cancels.`);
  const x=sel.row<0?cons(sel.col):asm.rows[sel.row].cells[sel.col];
  say(`Position ${sel.col+1}: `+(x?`${x.b}, quality ${x.edited?'edited':x.q}${x.t?', trimmed':''}`:'no data')+'. Type a base · Del = gap · + = insert · Ctrl/⌘+Z = undo');
}
function show(){const x=sel.col*W-view.scrollLeft; if(x<2*W||x>view.clientWidth-2*W) view.scrollLeft=sel.col*W-view.clientWidth/2; draw();info();}
const hidePop=()=>$('pop').hidden=true;
function colAt(e){const r=cv.getBoundingClientRect();return Math.max(0,Math.min(asm.cols-1,Math.floor((e.clientX-r.left+view.scrollLeft)/W)));}
function showPop(e){
  const p=$('pop');p.hidden=false;
  p.style.left=Math.max(8,Math.min(e.clientX-p.offsetWidth/2,innerWidth-p.offsetWidth-8))+'px';
  p.style.top=Math.max(8,e.clientY-p.offsetHeight-14)+'px';
}
view.addEventListener('mousedown',e=>{
  if(!asm||e.button!==0) return; hidePop();
  const r=cv.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
  if(x>view.clientWidth||y>view.clientHeight) return;
  const col=colAt(e);
  if(y>=52&&y<HD){sel={row:-1,col,end:col};draw();info();return;}
  if(y<HD) return;
  const row=Math.floor((y-HD+view.scrollTop)/(RH+TH)); if(row>=asm.rows.length) return;
  drag={row,col,end:col};sel=null;draw();
});
addEventListener('mousemove',e=>{
  if(!drag) return; const r=cv.getBoundingClientRect();
  if(e.clientX>r.left+view.clientWidth-24) view.scrollLeft+=W*2; else if(e.clientX<r.left+24) view.scrollLeft-=W*2;
  drag.end=colAt(e);draw();
});
addEventListener('mouseup',e=>{
  if(!drag) return; sel=drag;drag=null;draw();info();
  const x=asm.rows[sel.row].cells[sel.col];
  if(sel.col!==sel.end||(x&&x.t)) showPop(e);
});
// mask (or restore) in one read, or at the same columns in every read of the contig
const wholeContig=()=>$('scope-all').checked;
function masked(row,a,b,mode,all){return asm.rows.map(r=>r===row||all?trimCells(r.cells,a,b,mode):r.cells);}
const anyLive=list=>list.some(cells=>cells.some(c=>c&&!c.t));
function apply(next){asm.rows.forEach((r,k)=>{const changed=r.cells.some((c,i)=>c&&!!c.t!==!!next[k][i].t);r.cells=next[k];if(changed)remember(r);});}
function trim(mode){
  if(!asm||!sel||sel.row<0) return;
  const row=asm.rows[sel.row], a=Math.min(sel.col,sel.end), b=Math.max(sel.col,sel.end);
  if(mode==='near'){const f=row.cells.findIndex(Boolean);let l=row.cells.length-1;while(!row.cells[l])l--;mode=a-f<=l-b?'left':'right';}
  const next=masked(row,a,b,mode,false);
  if(!next[sel.row].some(c=>c&&!c.t)){hidePop();return say('That would trim everything.');}
  snapshot();apply(next);hidePop();draw();
  say(`${mode==='restore'?'Restored':'Trimmed'} in this read. Ctrl/⌘+Z undoes.`);
}
function remember(row){row.src.trim=keptRange(row,row.src.seq.length);row.src.manual=true;}
const state=()=>JSON.stringify({c:asm.rows.map(r=>r.cells),t:asm.rows.map(r=>[r.src.trim,!!r.src.manual]),o:over,ref:asm.ref,n:asm.cols});
function snapshot(){dirty=true;history.push(state());if(history.length>50)history.shift();future=[];}
function setSize(){$('spacer').style.width=(asm.cols*W+40)+'px';$('spacer').style.height=(rowY(asm.rows.length)+20)+'px';}
function restore(json){const s=JSON.parse(json);
  asm.rows.forEach((r,i)=>{r.cells=s.c[i];r.src.trim=s.t[i][0];r.src.manual=s.t[i][1];});hidePop();over=s.o;asm.ref=s.ref;asm.cols=s.n;sel=null;setSize();draw();}
function undo(){if(!history.length) return say('Nothing to undo.'); dirty=true; future.push(state()); restore(history.pop());}
function redo(){if(!future.length) return say('Nothing to redo.'); dirty=true; history.push(state()); restore(future.pop());}
function edit(b){
  if(sel.row<0){snapshot();over[sel.col]=b;return;}
  const x=asm.rows[sel.row].cells[sel.col]; if(!x) return;
  snapshot();asm.rows[sel.row].cells[sel.col]={...x,b,q:60,edited:true};
}
function insert(){
  snapshot();const c=sel.col;
  for(const r of asm.rows){const l=r.cells.slice(0,c).reverse().find(Boolean),n=r.cells.slice(c).find(Boolean);
    r.cells.splice(c,0,l&&n?{b:'-',q:Math.min(l.q,n.q),i:-1,t:!!(l.t&&n.t)}:null);}
  over.splice(c,0,null);if(asm.ref)asm.ref.splice(c,0,'-');asm.cols++;setSize();
}
function nextProblem(step=1){
  if(!asm) return; const from=sel?sel.col:(step>0?-1:0);
  for(let k=1;k<=asm.cols;k++){const c=((from+step*k)%asm.cols+asm.cols)%asm.cols; if(problem(c)){sel={row:-1,col:c,end:c};return show();}}
  say('No problem columns left.');
}
view.addEventListener('keydown',e=>{
  if(!asm) return;
  if(e.ctrlKey||e.metaKey||e.altKey) return;
  if(e.key==='Tab'){e.preventDefault();return nextProblem(e.shiftKey?-1:1);}
  if(!sel) return;
  if(e.key==='Escape'){sel=null;hidePop();return draw();}
  if(sel.col!==sel.end&&sel.row>=0){if(e.key==='Delete'||e.key==='Backspace'){e.preventDefault();trim('near');}return;}
  const k=e.key.toUpperCase();
  if(k.length===1&&'ACGTNRYSWKM-'.includes(k)){e.preventDefault();edit(k);sel.col=Math.min(asm.cols-1,sel.col+1);sel.end=sel.col;}
  else if(e.key==='Delete'||e.key==='Backspace'){e.preventDefault();edit('-');}
  else if(e.key==='+'){e.preventDefault();insert();}
  else if(e.key==='ArrowLeft'){e.preventDefault();sel.col=sel.end=Math.max(0,sel.col-1);}
  else if(e.key==='ArrowRight'){e.preventDefault();sel.col=sel.end=Math.min(asm.cols-1,sel.col+1);}
  else return;
  show();
});
function exportSCF(){
  if(!asm) return say('Open reads first.'); stash();
  const files=[];
  for(const c of contigs) for(const row of c.asm.rows){const r=rowToRead(row);
    if(r) files.push({name:row.name+'.scf',data:writeSCF(r,`NAME=${row.name}\nCONV=SangerWeb\nTRIM=trimmed bases removed\n`)});}
  if(!files.length) return say('Every read is completely trimmed.');
  files.length===1?save(files[0].name,files[0].data):save('reads_scf.zip',zipStore(files));
  say(`Exported ${files.length} read(s) as SCF.`);
}
// everything done to the reads, with 1-based inclusive positions
function annotations(){
  const keep=current, out={format:'SangerWeb annotations',version:1,
    coordinates:'1-based, inclusive. Read positions refer to the read as sequenced; consensus positions to the exported FASTA.',contigs:[]};
  contigs.forEach((_,ci)=>{openContig(ci);
    const {seq,col}=consensusText(), ctg={name:contigs.length>1?`consensus_${ci+1}`:'consensus',length:seq.length,sequence:seq,reads:[],consensusEdits:[],restrictionSites:[]};
    for(const row of asm.rows){
      const n=row.view.seq.length, pos=i=>row.flip?n-i:i+1, base=b=>row.flip&&b!=='-'?COMP[b]||'N':b, [s,e]=keptRange(row,n);
      const read={name:row.name,orientation:row.flip?'reverse':'forward',length:n,kept:e>s?{start:s+1,end:e}:null,edits:[],primers:[]};
      let last=0;
      for(const c of row.cells){ if(!c) continue;
        if(c.i>=0){last=c.i;if(c.b!==row.view.seq[c.i]) read.edits.push({type:c.b==='-'?'deletion':'substitution',position:pos(c.i),from:base(row.view.seq[c.i]),to:base(c.b)});}
        else if(c.b!=='-') read.edits.push({type:'insertion',[row.flip?'before':'after']:pos(last),to:base(c.b)});
      }
      // primer hits of the last search, if it is still active
      if(highlight) for(const h of hits.filter(h=>h.contig===ci&&asm.rows[h.row]===row))
        read.primers.push({name:h.name,sequence:h.seq,start:Math.min(pos(h.from),pos(h.to)),end:Math.max(pos(h.from),pos(h.to)),strand:(h.strand==='+')!==row.flip?'+':'-',mismatches:h.mm});
      ctg.reads.push(read);
    }
    over.forEach((b,c)=>{if(b!=null&&live(c).length){const p=col.indexOf(c);ctg.consensusEdits.push(p<0?{type:'deletion',after:col.filter(x=>x<c).length}:{type:'base',position:p+1,to:b});}});
    if(sites) for(const e of sites) for(const h of findSites(seq,e)) ctg.restrictionSites.push({enzyme:e.name,site:siteText(e),start:h.from+1,end:h.to+1,cutAfter:h.cut});
    out.contigs.push(ctg);
  });
  openContig(keep); return out;
}
function exportAnnotations(){
  if(!asm) return say('Open reads first.');
  save('annotations.json',JSON.stringify(annotations(),null,2));
  say('Annotations exported.'+(highlight?'':' No primer search active.')+(sites?'':' No restriction search active.'));
}
function save(name,text){const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/octet-stream'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}
function exportSeq(fastq){
  if(!asm) return; const keep=current; let fa='',fq='';
  contigs.forEach((_,i)=>{openContig(i);
    const k=Array.from({length:asm.cols},(_,c)=>cons(c)).filter(x=>x.b!=='-'), s=k.map(x=>x.b).join(''), n=contigs.length>1?`consensus_${i+1}`:'consensus';
    fa+=`>${n}\n${s.replace(/.{1,70}/g,'$&\n')}${s.length%70?'\n':''}`.replace(/\n\n/g,'\n');
    fq+=`@${n}\n${s}\n+\n${k.map(x=>String.fromCharCode(33+x.q)).join('')}\n`;});
  openContig(keep);
  save(fastq?'consensus.fastq':'consensus.fasta',fastq?fq:fa);
}
const stem=n=>n.replace(/\.phd\.\d+$/i,'').replace(/\.(ab1|abi)$/i,'');
async function load(list){
  const project=[...list].find(f=>/\.(swproj|sdproj)$/i.test(f.name));
  if(project){ if(dirty&&!confirm('Discard unsaved changes and open the project?')) return;
    try{openProject(await project.text());}catch(err){say(`${project.name}: ${err.message}`);} return; }
  if(reads.some(r=>r.demo)) try{$('primers').value=localStorage.getItem('primers')||'';}catch{}
  const errors=[], files=[...list].sort((a,b)=>/\.phd\./i.test(a.name)-/\.phd\./i.test(b.name));
  for(const f of files){
    try{
      if(/\.phd\.\d+$/i.test(f.name)){
        const r=reads.find(r=>r.name===stem(f.name)); if(!r) throw new Error('open the matching .ab1 as well');
        Object.assign(r,parsePHD(await f.text()),{hasQual:true});
      } else {
        const r=parseAB1(await f.arrayBuffer()); r.name=stem(f.name);
        reads=reads.filter(x=>x.name!==r.name&&!x.demo); reads.push(r);
      }
    }catch(err){errors.push(`${f.name}: ${err.message}`);}
  }
  if(reads.length) build();
  if(errors.length) say(errors.join(' | '));
}
function demo(){
  let s=11;const rnd=()=>(s=(s*16807)%2147483647)/2147483647;
  const truth=Array.from({length:420},()=>'ACGT'[rnd()*4|0]);
  const make=(name,bases,het)=>{
    const n=bases.length*12+12,trace={A:Array(n).fill(0),C:Array(n).fill(0),G:Array(n).fill(0),T:Array(n).fill(0)};
    const peaks=bases.map((_,i)=>i*12+9),qual=[],seq=bases.slice();
    bases.forEach((b,i)=>{const bad=i<15||i>bases.length-60, amp=800+rnd()*500;
      const add=(x,h)=>{for(let d=-8;d<=8;d++){const p=peaks[i]+d; if(p>=0&&p<n) trace[x][p]+=Math.round(h*Math.exp(-d*d/18));}};
      add(b,amp); if(bad) add('ACGT'[rnd()*4|0],amp*.7); if(i===het) add(b==='A'?'G':'A',amp*.8);
      qual.push(bad?6+(rnd()*12|0):35+(rnd()*20|0));});
    return {name,trace,seq,qual,peaks,hasQual:true,demo:true};
  };
  const f=make('demo_forward',truth.slice(0,330),180);
  const rv=revcomp(make('demo_reverse',truth.slice(90),-1)); rv.seq[150]=rv.seq[150]==='C'?'G':'C'; rv.qual[150]=12;
  reads=[f,rv];ref=null;highlight=false;flipped.clear();build();
  // primers cut from the demo template: one per end, plus an internal site
  const cut=(a,b)=>truth.slice(a,b).join('');
  $('primers').value=`>demo-F\n${cut(20,40)}\n>demo-R\n${rcSeq(cut(340,360))}\n>demo-internal\n${cut(200,220)}\n`;
}
$('files').onchange=e=>{load(e.target.files);e.target.value='';};
$('reffile').onchange=async e=>{const f=e.target.files[0]; if(!f) return;
  const t=(await f.text()).split(/^>.*$/m).find(x=>x.trim())||''; ref=[...t.toUpperCase().replace(/[^ACGTRYSWKMBDHVN]/g,'')];
  if(ref.length>5000){ref=null;return say('Reference is limited to 5000 bases.');}
  e.target.value=''; reads.length?rebuild():say('Reference loaded. Now open the reads.');};
$('demo').onclick=demo;$('asm').onclick=rebuild;$('undo').onclick=()=>{if(asm)undo();};
$('prob').onclick=()=>{nextProblem();view.focus();};
$('fa').onclick=()=>exportSeq(false);$('fq').onclick=()=>exportSeq(true);
// menus and shortcuts
const menus=[...document.querySelectorAll('.menu')], closeMenus=()=>menus.forEach(m=>m.classList.remove('open'));
for(const m of menus){const t=m.querySelector('.title');
  t.onclick=()=>{const o=m.classList.contains('open');closeMenus();m.classList.toggle('open',!o);};
  t.onmouseenter=()=>{if(menus.some(x=>x.classList.contains('open'))){closeMenus();m.classList.add('open');}};
  m.querySelector('.drop').addEventListener('click',e=>{if(e.target.closest('button'))closeMenus();});}
addEventListener('mousedown',e=>{if(!e.target.closest('.menu'))closeMenus();});
document.querySelectorAll('[data-run]').forEach(b=>b.onclick=()=>$(b.dataset.run).click());
$('m-open').onclick=()=>$('files').click();$('m-ref').onclick=()=>$('reffile').click();
$('redo').onclick=()=>{if(asm)redo();};$('prev').onclick=()=>{nextProblem(-1);view.focus();};
$('ins').onclick=()=>{if(sel){insert();draw();}else say('Click a position first.');};
for(const m of ['left','right','restore']) $('t-'+m+'2').onclick=()=>{if(sel&&sel.row>=0)trim(m);else say('Drag across a read first.');};
const zoomBy=d=>{$('zoom').value=+$('zoom').value+d;$('zoom').oninput();};
$('zin').onclick=()=>zoomBy(2);$('zout').onclick=()=>zoomBy(-2);
$('scf').onclick=exportSCF;$('m-save').onclick=saveProject;$('m-openp').onclick=()=>$('pfiles').click();
$('pfiles').onchange=e=>{load(e.target.files);e.target.value='';};
addEventListener('beforeunload',e=>{if(dirty&&!reads.some(r=>r.demo)){e.preventDefault();e.returnValue='';}});$('annot').onclick=exportAnnotations;
$('help').onclick=()=>$('helpbox').showModal();
addEventListener('keydown',e=>{
  if(e.key==='Escape') closeMenus();
  if(!(e.ctrlKey||e.metaKey)) return; const k=e.key.toLowerCase();
  const id=k==='f'?'m-find':k==='o'?'m-open':k==='s'?'m-save':k==='y'||(k==='z'&&e.shiftKey)?'redo':k==='z'?'undo':null;
  if(id){e.preventDefault();$(id).click();}
});
// primer search
const columns=(row,h)=>{let a=-1,b=-1;row.cells.forEach((c,k)=>{if(c&&c.i>=h.from&&c.i<=h.to){if(a<0)a=k;b=k;}});return a<0?null:[a,b];};
// a hit in the first half of a read trims its start, otherwise its end
// only hits close to a read end are bulk-trimmed; an internal site may be real sequence
const atEnd=h=>Math.min(h.from,contigs[h.contig].asm.rows[h.row].view.seq.length-1-h.to)<=60;
const side=h=>(h.from+h.to)/2<contigs[h.contig].asm.rows[h.row].view.seq.length/2?'left':'right';
function search(){
  if(!asm) return say('Open reads first.');
  const list=parsePrimers($('primers').value), max=Math.max(0,Math.min(5,+$('mm').value||0));
  if(!reads.some(r=>r.demo)) try{localStorage.setItem('primers',$('primers').value);}catch{}
  highlight=true; clearHits(); if(!list.length) return say('No valid primers (at least 8 IUPAC letters each).');
  stash();
  contigs.forEach((c,k)=>c.asm.rows.forEach((row,n)=>{for(const p of list) for(const h of findPrimer(row.view.seq,p.seq,Math.min(max,Math.floor(p.seq.length/5)))) hits.push({...h,contig:k,row:n,name:p.name,seq:p.seq});}));
  for(const h of hits){const b=document.createElement('button'),s=document.createElement('small'),row=contigs[h.contig].asm.rows[h.row];
    b.textContent=h.name; s.textContent=`${row.name} · bases ${h.from+1}–${h.to+1} · ${h.strand==='+'?'as written':'reverse complement'} · ${h.mm} mismatch${h.mm===1?'':'es'} · ${atEnd(h)?'near the '+(side(h)==='left'?'start':'end'):'INTERNAL, not bulk-trimmed'}`;
    b.append(s); b.onclick=()=>{if(h.contig!==current)openContig(h.contig);const cs=columns(asm.rows[h.row],h);if(!cs)return;sel={row:h.row,col:cs[0],end:cs[1]};view.scrollTop=h.row*(RH+TH);view.scrollLeft=cs[0]*W-view.clientWidth/3;draw();info();};
    $('hits').append(b);}
  if(!hits.length) $('hits').textContent='No hits.';
  $('trimbox').hidden=!hits.some(atEnd); $('clearhl').hidden=!hits.length; say(`${hits.length} primer hit(s).`); draw();
}
function clearHits(){hits=[];$('hits').textContent='';$('trimbox').hidden=true;$('clearhl').hidden=true;}
// good bases that whole-contig masking would take from reads other than the one with the primer
function collateral(){
  let n=0;
  for(const h of hits.filter(atEnd)){const rows=contigs[h.contig].asm.rows,row=rows[h.row],cs=columns(row,h);if(!cs)continue;
    let most=0;rows.forEach(r=>{if(r===row)return;const m=r.cells.filter((c,k)=>c&&!c.t&&(side(h)==='left'?k<=cs[1]:k>=cs[0])).length;most=Math.max(most,m);});
    n=Math.max(n,most);}
  return n;
}
function trimAll(){
  if(!hits.length) return; stash();
  if(wholeContig()){const n=collateral();
    if(n>60&&!confirm(`Trimming the whole assembly also removes up to ${n} good bases from another read. This is normal for amplicon primers only if reads run past the primer. Continue?`)) return;}
  const keep=current; let done=0,skipped=0;
  for(const k of new Set(hits.filter(atEnd).map(h=>h.contig))){
    openContig(k); const before=state(); let changed=false;
    for(const h of hits.filter(h=>h.contig===k&&atEnd(h))){const row=asm.rows[h.row],cs=columns(row,h);if(!cs)continue;
      const next=masked(row,cs[0],cs[1],side(h),wholeContig());
      if(anyLive(next)){apply(next);done++;changed=true;} else skipped++;}
    if(changed){dirty=true;history.push(before);future.length=0;}
  }
  openContig(keep);
  say(`Trimmed ${done} primer hit(s) in ${wholeContig()?'the whole assembly':'their reads'}.`+(skipped?` ${skipped} skipped: nothing would be left.`:'')+' Undo works per contig.');
}
const openFinder=()=>{openPanel('finder');$('primers').focus();};
$('findbtn').onclick=()=>$('finder').hidden?openFinder():$('finder').hidden=true;
$('m-find').onclick=openFinder;$('fclose').onclick=()=>{$('finder').hidden=true;draw();};
$('clearhl').onclick=()=>{highlight=false;clearHits();draw();};
$('search').onclick=search;$('trimall').onclick=trimAll;
$('pfile').onchange=async e=>{const f=e.target.files[0];if(!f)return;$('primers').value=await f.text();e.target.value='';};
try{$('primers').value=localStorage.getItem('primers')||'';}catch{}
try{if(localStorage.getItem('scope')==='all') $('scope-all').checked=true;}catch{}
for(const i of ['scope-read','scope-all']) $(i).onchange=()=>{try{localStorage.setItem('scope',wholeContig()?'all':'read');}catch{}
  say(wholeContig()?'Trim primers will trim all reads of a contig.':'Trim primers will trim only the read with the hit.');};
// restriction sites on the consensus
function consensusText(){let seq='';const col=[];for(let c=0;c<asm.cols;c++){const b=cons(c).b;if(b!=='-'){seq+=b;col.push(c);}}return {seq,col};}
function searchSites(){
  if(!asm) return say('Open reads first.');
  const {list,unknown}=pickEnzymes([...chosen,$('enz').value].join(' ')), box=$('sites'), {seq,col}=consensusText(); box.textContent='';
  sites=list; let total=0; const none=[];
  for(const e of list){const found=findSites(seq,e); if(!found.length){none.push(e.name);continue;} total+=found.length;
    const b=document.createElement('button'),s=document.createElement('small'),cuts=[...new Set(found.map(h=>h.cut))].filter(x=>x>0&&x<seq.length).sort((p,q)=>p-q);
    const frag=[0,...cuts,seq.length].slice(1).map((x,i)=>x-[0,...cuts][i]).sort((p,q)=>q-p);
    b.textContent=`${e.name} · ${found.length} site${found.length>1?'s':''}`;
    s.textContent=`cuts after base ${cuts.join(', ')||'–'} · fragments ${frag.join(' + ')} bp`; b.append(s);
    let next=0; b.onclick=()=>{const h=found[next++%found.length];sel={row:-1,col:col[h.from],end:col[h.to]};show();};
    box.append(b);}
  if(none.length){const p=document.createElement('small');p.textContent='No site: '+none.join(', ');box.append(p);}
  $('siteclear').hidden=false; draw();
  say(`${total} site(s) in this contig (${seq.length} bp).`+(unknown.length?' Not recognised: '+unknown.join(', '):''));
}
function clearSites(){sites=null;$('sites').textContent='';$('siteclear').hidden=true;}
// reverse complement the whole contig on screen, including its undo history
function flipState(json){const s=JSON.parse(json);
  s.c=s.c.map((cells,r)=>{const n=asm.rows[r].view.seq.length;return cells.reverse().map(c=>c&&{...c,b:COMP[c.b]||'N',i:c.i<0?-1:n-1-c.i});});
  s.o=s.o.reverse().map(b=>b==null?b:COMP[b]||'N'); if(s.ref) s.ref=s.ref.reverse().map(b=>b?COMP[b]||'N':b);
  return JSON.stringify(s);}
function flipContig(){
  if(!asm) return say('Open reads first.'); dirty=true;
  const now=flipState(state()), h=history.map(flipState), f=future.map(flipState);
  for(const row of asm.rows){row.view=revcomp(row.view);row.flip=!row.flip;}
  restore(now); history.splice(0,history.length,...h); future.splice(0,future.length,...f);
  const key=asm.rows.map(r=>r.name).sort().join('|'); flipped.has(key)?flipped.delete(key):flipped.add(key);
  view.scrollLeft=0; if(highlight) search(); if(sites) searchSites(); draw(); say('Contig reverse-complemented.');
}
const openPanel=id=>{for(const p of ['finder','cutter']) $(p).hidden=p!==id;};
$('rcbtn').onclick=$('m-rc').onclick=flipContig;
const openCutter=()=>{openPanel('cutter');};
$('cutbtn').onclick=()=>$('cutter').hidden?openCutter():openPanel();
$('m-sites').onclick=openCutter;$('cclose').onclick=()=>openPanel();
// enzyme dropdown: type to filter (name or site), pick several; none picked = all
const chosen=[]; let options=[],active=0;
function renderChips(){
  const box=$('chips'); box.textContent='';
  for(const n of chosen){const b=document.createElement('button');b.textContent=n+' ×';b.title='Remove '+n;
    b.onclick=()=>{chosen.splice(chosen.indexOf(n),1);renderChips();};box.append(b);}
  $('sitesearch').textContent=chosen.length?`Search ${chosen.length} enzyme${chosen.length>1?'s':''}`:'Search all enzymes';
}
function renderList(){
  const list=$('enzlist'),q=$('enz').value.trim(); list.textContent='';
  options=matchEnzymes(q).filter(e=>!chosen.includes(e.name)).map(e=>({value:e.name,name:e.name,site:siteText(e)}));
  const own=q.toUpperCase();
  if(/^[ACGTRYSWKMBDHVN^]{4,}$/.test(own)&&own.split('^').length<=2) options.push({value:own,name:'Use own site',site:own});
  active=Math.max(0,Math.min(active,options.length-1));
  options.forEach((o,k)=>{const d=document.createElement('div');d.role='option';d.className=k===active?'on':'';d.ariaSelected=k===active;
    const a=document.createElement('b'),s=document.createElement('code');a.textContent=o.name;s.textContent=o.site;d.append(a,s);
    d.onmousedown=e=>{e.preventDefault();choose(k);};list.append(d);});
  if(!options.length) list.textContent='No match';
  list.hidden=false; list.querySelector('.on')?.scrollIntoView({block:'nearest'});
}
function choose(k){const o=options[k]; if(!o) return; if(!chosen.includes(o.value)) chosen.push(o.value);
  $('enz').value='';active=0;renderChips();renderList();}
const closeList=()=>$('enzlist').hidden=true;
$('enz').oninput=()=>{active=0;renderList();};
$('enz').onfocus=$('enz').onclick=renderList;
$('enz').onblur=closeList;
$('enz').onkeydown=e=>{
  const open=!$('enzlist').hidden;
  if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();if(open)active=(active+(e.key==='ArrowDown'?1:-1)+options.length)%(options.length||1);renderList();}
  else if(e.key==='Enter'){e.preventDefault();if(open&&$('enz').value.trim())choose(active);else{closeList();searchSites();}}
  else if(e.key==='Escape'){e.stopPropagation();closeList();}
  else if(e.key==='Backspace'&&!$('enz').value&&chosen.length){chosen.pop();renderChips();renderList();}
};
$('sitesearch').onclick=searchSites;renderChips();
$('siteclear').onclick=()=>{clearSites();draw();};
$('gain').oninput=draw;view.addEventListener('scroll',()=>{hidePop();draw();});addEventListener('resize',draw);
// zoom the base width, keeping the position under the pointer (px from the left of the view) in place
function zoomTo(width,px=view.clientWidth/2){
  const at=(view.scrollLeft+px)/W; W=Math.max(4,Math.min(32,width)); $('zoom').value=W;
  if(asm){hidePop();setSize();view.scrollLeft=at*W-px;} draw();
}
$('zoom').oninput=()=>zoomTo(+$('zoom').value);
const pxOf=x=>x-cv.getBoundingClientRect().left;
// trackpad pinch (and Ctrl+wheel) arrives as a wheel event with ctrlKey in Chrome, Edge, Firefox and Electron
view.addEventListener('wheel',e=>{if(!e.ctrlKey&&!e.metaKey)return;e.preventDefault();
  const d=Math.max(-40,Math.min(40,e.deltaY*(e.deltaMode?16:1)));zoomTo(W*Math.exp(-d*.012),pxOf(e.clientX));},{passive:false});
// Safari trackpad
let gestureStart=0;
view.addEventListener('gesturestart',e=>{e.preventDefault();gestureStart=W;});
view.addEventListener('gesturechange',e=>{e.preventDefault();if(!pinch)zoomTo(gestureStart*e.scale,pxOf(e.clientX));});
// touch screens: two fingers
let pinch=null;
const spread=t=>Math.hypot(t[0].clientX-t[1].clientX,t[0].clientY-t[1].clientY);
view.addEventListener('touchstart',e=>{if(e.touches.length===2){drag=null;pinch={d:spread(e.touches),w:W};}},{passive:true});
view.addEventListener('touchmove',e=>{if(!pinch||e.touches.length!==2)return;e.preventDefault();
  zoomTo(pinch.w*spread(e.touches)/pinch.d,pxOf((e.touches[0].clientX+e.touches[1].clientX)/2));},{passive:false});
view.addEventListener('touchend',e=>{if(e.touches.length<2)pinch=null;});
$('cut').onchange=()=>{for(const r of reads) r.manual=false;rebuild();};
for(const m of ['left','right','restore']) $('t-'+m).onclick=()=>{trim(m);view.focus();};
$('map').onmousedown=e=>{if(asm) view.scrollLeft=e.offsetX/$('map').clientWidth*asm.cols*W-view.clientWidth/2;};
$('theme').onclick=()=>{const r=document.documentElement;r.dataset.theme=r.dataset.theme==='dark'?'light':'dark';
  try{localStorage.setItem('theme',r.dataset.theme);}catch{} palette();draw();};
$('demo2').onclick=demo;
let saved;try{saved=localStorage.getItem('theme');}catch{}
document.documentElement.dataset.theme=saved||(matchMedia('(prefers-color-scheme: dark)').matches?'dark':'light');palette();
addEventListener('dragover',e=>e.preventDefault());addEventListener('drop',e=>{e.preventDefault();load(e.dataTransfer.files);});
document.fonts.ready.then(()=>draw()); // canvas text drawn before the font arrived
})();
