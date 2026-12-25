/*
Copyright (C) 2026 Sergio Vargas, Biodatum (biodatum.io)
SPDX-License-Identifier: GPL-3.0-or-later
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General
Public License as published by the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. It is distributed WITHOUT ANY WARRANTY. See the file LICENSE.
*/
// ---- core: parsing, trimming, alignment, consensus ----
const BASES='ACGT';
const COMP={A:'T',T:'A',G:'C',C:'G',R:'Y',Y:'R',S:'S',W:'W',K:'M',M:'K',B:'V',V:'B',D:'H',H:'D',N:'N','-':'-'};
const IUPAC={AG:'R',CT:'Y',CG:'S',AT:'W',GT:'K',AC:'M'};
function parseAB1(buf){
  const dv=new DataView(buf), str=(o,n)=>String.fromCharCode(...new Uint8Array(buf,o,n));
  if(dv.byteLength<34||str(0,4)!=='ABIF') throw new Error('Not an ABIF (.ab1) file');
  const n=dv.getInt32(18), off=dv.getInt32(26), tags={};
  for(let i=0;i<n;i++){
    const e=off+i*28, size=dv.getInt32(e+16);
    tags[str(e,4)+dv.getInt32(e+4)]={num:dv.getInt32(e+12),size,at:size<=4?e+20:dv.getInt32(e+20)};
  }
  const shorts=k=>{const t=tags[k]; if(!t) return null; const a=[]; for(let i=0;i<t.num;i++) a.push(dv.getInt16(t.at+2*i)); return a;};
  const chars=k=>tags[k]?str(tags[k].at,tags[k].num):null;
  const order=chars('FWO_1')||'GATC', trace={};
  for(let i=0;i<4;i++){const d=shorts('DATA'+(9+i)); if(!d) throw new Error('No processed trace data (raw, unanalysed file?)'); trace[order[i]]=d;}
  const seq=(chars('PBAS2')||chars('PBAS1')||'').toUpperCase();
  const peaks=shorts('PLOC2')||shorts('PLOC1');
  if(!seq||!peaks) throw new Error('No base calls in file');
  const q=tags.PCON2||tags.PCON1;
  const qual=[...seq].map((_,i)=>q&&i<q.num?dv.getUint8(q.at+i):0);
  return {trace,seq:[...seq],qual,peaks:peaks.slice(0,seq.length),hasQual:!!q};
}
// phred .phd.1: "base qual peakindex" lines between BEGIN_DNA and END_DNA
function parsePHD(text){
  const m=text.match(/BEGIN_DNA\s*([\s\S]*?)\s*END_DNA/); if(!m) throw new Error('No BEGIN_DNA block');
  const seq=[],qual=[],peaks=[];
  for(const line of m[1].split(/\r?\n/)){const [b,q,p]=line.trim().split(/\s+/); if(!b) continue; seq.push(b.toUpperCase()); qual.push(+q); peaks.push(+p);}
  return {seq,qual,peaks};
}
function revcomp(r){
  const n=r.trace.A.length, trace={};
  for(const b of BASES) trace[b]=r.trace[COMP[b]].slice().reverse();
  return {...r,trace,seq:r.seq.slice().reverse().map(b=>COMP[b]||'N'),qual:r.qual.slice().reverse(),peaks:r.peaks.slice().reverse().map(p=>n-1-p)};
}
// Mott trimming (the algorithm behind phred's trim_alt): best-scoring segment of (cutoff - P_error)
function mottTrim(qual,cutoff){
  let best=0,sum=0,start=0,s=0,e=0;
  for(let i=0;i<qual.length;i++){
    sum+=cutoff-Math.pow(10,-qual[i]/10);
    if(sum<0){sum=0;start=i+1;} else if(sum>best){best=sum;s=start;e=i+1;}
  }
  return [s,e];
}
// overlap (free end gaps) alignment; returns ops [i,j] with -1 for a gap
function align(a,b){
  const n=a.length,m=b.length,W=m+1,S=new Int32Array((n+1)*W),T=new Uint8Array((n+1)*W),GAP=-6;
  const sc=(x,y)=>!'ACGT'.includes(x)||!'ACGT'.includes(y)?0:x===y?2:-3;
  for(let i=1;i<=n;i++) for(let j=1;j<=m;j++){
    const k=i*W+j; let v=S[k-W-1]+sc(a[i-1],b[j-1]),t=0;
    const u=S[k-W]+GAP, l=S[k-1]+GAP;
    if(u>v){v=u;t=1;} if(l>v){v=l;t=2;}
    S[k]=v;T[k]=t;
  }
  let bi=n,bj=m,best=-1e9;
  for(let j=0;j<=m;j++) if(S[n*W+j]>best){best=S[n*W+j];bi=n;bj=j;}
  for(let i=0;i<=n;i++) if(S[i*W+m]>best){best=S[i*W+m];bi=i;bj=m;}
  const ops=[]; for(let i=n;i>bi;i--) ops.push([i-1,-1]); for(let j=m;j>bj;j--) ops.push([-1,j-1]);
  let i=bi,j=bj;
  while(i>0&&j>0){const t=T[i*W+j]; if(t===0) ops.push([--i,--j]); else if(t===1) ops.push([--i,-1]); else ops.push([-1,--j]);}
  while(i>0) ops.push([--i,-1]); while(j>0) ops.push([-1,--j]);
  return {score:best,ops:ops.reverse()};
}
// cell: {b:base,q:quality,i:index in read or -1} ; null = outside the read
function consensusColumn(cells){
  cells=cells.filter(c=>c&&!c.t);
  if(cells.some(c=>c&&c.edited)) cells=cells.filter(c=>c&&c.edited);
  const w={A:0,C:0,G:0,T:0,'-':0},max={A:0,C:0,G:0,T:0};let any=false;
  for(const c of cells){ if(!c) continue; any=true; const q=Math.max(c.q,1);
    if(c.b in w) w[c.b]+=q;
    else for(const k in IUPAC) if(IUPAC[k]===c.b) for(const x of k) w[x]+=q/2;
    if(c.b in max) max[c.b]=Math.max(max[c.b],c.q);
  }
  if(!any) return {b:'-',q:0};
  const r=Object.keys(w).sort((x,y)=>w[y]-w[x]), total=Object.values(w).reduce((x,y)=>x+y,0);
  if(total===0) return {b:'N',q:0};
  let b=r[0]; const q=Math.max(0,Math.min(90,Math.round(2*w[b]-total)));
  if(b!=='-'&&r[1]!=='-'&&max[b]>=20&&max[r[1]]>=20) return {b:IUPAC[[b,r[1]].sort().join('')],q:0,conflict:true};
  return {b,q};
}
// progressive assembly. reads: [{seq,qual,trim:[s,e]}]; refSeq optional (not part of consensus)
function assemble(reads,refSeq,minScore=40){
  const rows=[],failed=[];
  const todo=reads.map((r,k)=>k);
  const clipped=r=>r.seq.slice(r.trim[0],r.trim[1]);
  let cols=0, ref=null;
  if(refSeq){ref=[...refSeq];cols=ref.length;}
  else if(todo.length){
    const k=todo.shift(),r=reads[k];
    rows.push({k,flip:false,cells:clipped(r).map((b,i)=>({b,q:r.qual[i+r.trim[0]],i:i+r.trim[0]}))});
    cols=rows[0].cells.length;
  }
  const template=()=>Array.from({length:cols},(_,c)=>{
    if(ref&&ref[c]!=null&&ref[c]!=='-') return ref[c];
    const x=consensusColumn(rows.map(r=>r.cells[c])).b; if(x!=='-') return x;
    const hit=rows.find(r=>r.cells[c]&&r.cells[c].b!=='-'); return hit?hit.cells[c].b:'N';});
  while(todo.length){
    const t=template(); let pick=null;
    for(const k of todo){
      const r=reads[k], f=align(t,clipped(r)), rc=revcomp(r);
      const rs=rc.seq.slice(r.seq.length-r.trim[1], r.seq.length-r.trim[0]), v=align(t,rs);
      const c=f.score>=v.score?{k,flip:false,...f}:{k,flip:true,...v};
      if(!pick||c.score>pick.score) pick=c;
    }
    if(pick.score<minScore){failed.push(...todo);break;}
    todo.splice(todo.indexOf(pick.k),1);
    const src=reads[pick.k], r=pick.flip?revcomp(src):src;
    const s=pick.flip?src.seq.length-src.trim[1]:src.trim[0], e=pick.flip?src.seq.length-src.trim[0]:src.trim[1];
    // drop read-only / template-only overhang gaps, keep true internal gaps
    const newRows=rows.map(()=>[]), mine=[], newRef=[]; let used=0;
    for(const [ti,j] of pick.ops){
      if(ti>=0){
        rows.forEach((row,x)=>newRows[x].push(row.cells[ti]||null));
        if(ref) newRef.push(ref[ti]);
        if(j>=0){mine.push({b:r.seq[s+j],q:r.qual[s+j],i:s+j});used++;}
        else mine.push(used>0&&used<e-s?{b:'-',q:Math.min(r.qual[s+used-1],r.qual[s+used]),i:-1}:null);
      } else {
        rows.forEach((row,x)=>{
          let l=null,rr=null;
          for(let c=newRows[x].length-1;c>=0;c--) if(newRows[x][c]){l=newRows[x][c];break;}
          const inside=l&&row.cells.slice(nextCol(pick.ops,newRows[x].length)).some(Boolean);
          newRows[x].push(inside?{b:'-',q:l.q,i:-1}:null);
        });
        if(ref) newRef.push('-');
        mine.push({b:r.seq[s+j],q:r.qual[s+j],i:s+j});used++;
      }
    }
    rows.forEach((row,x)=>row.cells=newRows[x]);
    if(ref) ref=newRef;
    rows.push({k:pick.k,flip:pick.flip,cells:mine});
    cols=mine.length;
  }
  return {rows,cols,ref,failed};
}
// number of old template columns consumed before output column `len`
function nextCol(ops,len){let c=0;for(let x=0;x<len;x++) if(ops[x][0]>=0)c++;return c;}
// place the trimmed ends next to the aligned part, flagged t (shown, not used)
function addOverhangs(asm){
  const info=asm.rows.map(row=>{const c=row.cells;let f=c.findIndex(Boolean),l=c.length-1;while(l>f&&!c[l])l--;
    const own=c.filter(x=>x&&x.i>=0).map(x=>x.i);
    return {f,l,s:Math.min(...own),e:Math.max(...own)+1,n:row.view.seq.length};});
  const left=Math.max(0,...info.map(p=>p.s-p.f)), right=Math.max(0,...info.map(p=>p.n-p.e-(asm.cols-1-p.l)));
  const pad=(a,v)=>Array(left).fill(v).concat(a,Array(right).fill(v));
  asm.rows.forEach((row,x)=>{const p=info[x],c=pad(row.cells,null),v=row.view;
    const put=(col,i)=>c[col]={b:v.seq[i],q:v.qual[i],i,t:true};
    for(let k=1;k<=p.s;k++) put(left+p.f-k,p.s-k);
    for(let k=0;k<p.n-p.e;k++) put(left+p.l+1+k,p.e+k);
    row.cells=c;});
  if(asm.ref) asm.ref=pad(asm.ref,'');
  asm.cols+=left+right;
}
// trim or restore part of a row. mode: 'left' (start..b), 'right' (a..end), 'restore' (a..b)
function trimCells(cells,a,b,mode){
  const lo=mode==='left'?0:a, hi=mode==='right'?cells.length-1:b;
  return cells.map((c,k)=>c&&k>=lo&&k<=hi?{...c,t:mode!=='restore'}:c);
}
// kept range of the original read, from the row's flags
function keptRange(row,len){
  const own=row.cells.filter(c=>c&&!c.t&&c.i>=0).map(c=>c.i);
  if(!own.length) return [0,0];
  const s=Math.min(...own),e=Math.max(...own)+1;
  return row.flip?[len-e,len-s]:[s,e];
}
// primer search (for trimming): IUPAC aware, both strands, mismatches but no indels
const AMB={A:'A',C:'C',G:'G',T:'T',R:'AG',Y:'CT',S:'CG',W:'AT',K:'GT',M:'AC',B:'CGT',D:'AGT',H:'ACT',V:'ACG',N:'ACGT'};
function parsePrimers(text){
  const out=[];let name=null,buf='';
  const add=(n,s)=>{s=s.toUpperCase().replace(/U/g,'T');if(s.length>=8&&[...s].every(x=>x in AMB))out.push({name:n||'primer '+(out.length+1),seq:s});};
  for(const line of text.split(/\r?\n/).map(l=>l.trim()).filter(Boolean)){
    if(line[0]==='>'){if(name!==null)add(name,buf);name=line.slice(1).trim();buf='';}
    else if(name!==null) buf+=line.replace(/\s/g,'');
    else{const p=line.split(/[\s,;]+/);const s=p.pop();add(p.join(' '),s);}
  }
  if(name!==null)add(name,buf);
  return out;
}
const rcSeq=s=>[...s].reverse().map(b=>COMP[b]).join('');
// hits on a read; strand '+' means the read contains the primer as written, '-' its reverse complement
function findPrimer(seq,primer,maxMis){
  const hits=[];
  for(const [strand,p] of [['+',primer],['-',rcSeq(primer)]]){
    let best=[];
    for(let i=0;i+p.length<=seq.length;i++){
      let mm=0;for(let k=0;k<p.length&&mm<=maxMis;k++) if(!AMB[p[k]].includes(seq[i+k])) mm++;
      if(mm>maxMis) continue;
      const h={from:i,to:i+p.length-1,mm,strand},prev=best[best.length-1];
      if(prev&&i<=prev.to){if(mm<prev.mm)best[best.length-1]=h;} else best.push(h);
    }
    hits.push(...best);
  }
  return hits;
}
// restriction sites; ^ marks the cut on the top strand
const ENZYMES='AluI AG^CT,ApaI GGGCC^C,AseI AT^TAAT,BamHI G^GATCC,BglII A^GATCT,ClaI AT^CGAT,DraI TTT^AAA,EcoRI G^AATTC,EcoRV GAT^ATC,HaeIII GG^CC,HindIII A^AGCTT,HinfI G^ANTC,KpnI GGTAC^C,MboI ^GATC,MspI C^CGG,NcoI C^CATGG,NdeI CA^TATG,NheI G^CTAGC,NotI GC^GGCCGC,PstI CTGCA^G,PvuII CAG^CTG,RsaI GT^AC,SacI GAGCT^C,SalI G^TCGAC,SmaI CCC^GGG,SpeI A^CTAGT,SphI GCATG^C,SspI AAT^ATT,TaqI T^CGA,XbaI T^CTAGA,XhoI C^TCGAG'
  .split(',').map(x=>{const [name,s]=x.split(' ');return {name,site:s.replace('^',''),cut:s.indexOf('^')};});
// query: enzyme names and/or own sites such as GAAT^TC; empty = all built-in enzymes
function pickEnzymes(query){
  const words=query.split(/[\s,;]+/).filter(Boolean); if(!words.length) return {list:ENZYMES,unknown:[]};
  const list=[],unknown=[];
  for(const w of words){const e=ENZYMES.find(e=>e.name.toLowerCase()===w.toLowerCase()),s=w.toUpperCase().replace('^','');
    if(e) list.push(e);
    else if(s.length>=4&&[...s].every(x=>x in AMB)) list.push({name:w.toUpperCase(),site:s,cut:w.includes('^')?w.indexOf('^'):0});
    else unknown.push(w);}
  return {list,unknown};
}
const siteText=e=>e.site.slice(0,e.cut)+'^'+e.site.slice(e.cut);
// fuzzy: all typed letters in order; prefix and adjacent letters rank higher. -1 = no match
function fuzzy(query,text){
  const q=query.toLowerCase(),t=text.toLowerCase(); let score=0,at=-1;
  for(const ch of q){const k=t.indexOf(ch,at+1); if(k<0) return -1; score+=k===at+1?3:1; at=k;}
  return score+(t.startsWith(q)?10:t.includes(q)?5:0)-t.length/100;
}
function matchEnzymes(query){
  const q=query.trim().replace('^',''); if(!q) return ENZYMES;
  return ENZYMES.map(e=>({e,s:Math.max(fuzzy(q,e.name),fuzzy(q.replace(/[1235]/g,d=>({1:'i',2:'ii',3:'iii',5:'v'})[d]),e.name),e.site.includes(q.toUpperCase())?8:-1)})).filter(x=>x.s>=0).sort((a,b)=>b.s-a.s).map(x=>x.e);
}
// linear sequence; only unambiguous matches. from/to are 0-based, cut = bases left of the cut
function findSites(seq,e){
  const hits=[],n=e.site.length,pats=[[e.site,e.cut]],rc=rcSeq(e.site); if(rc!==e.site) pats.push([rc,n-e.cut]);
  for(let i=0;i+n<=seq.length;i++) for(const [p,cut] of pats){
    let k=0;while(k<n&&'ACGT'.includes(seq[i+k])&&AMB[p[k]].includes(seq[i+k]))k++;
    if(k===n){hits.push({from:i,to:i+n-1,cut:i+cut});break;}}
  return hits;
}
// the read as edited: trimmed parts and deleted bases left out, in the orientation it was sequenced
function rowToRead(row){
  const v=row.view, live=row.cells.filter(c=>c&&!c.t), own=live.filter(c=>c.i>=0);
  if(!own.length) return null;
  // trace window: half way to the neighbouring peaks outside the kept part
  const i0=own[0].i, i1=own[own.length-1].i, P=v.peaks, len=v.trace.A.length;
  const from=i0>0?Math.ceil((P[i0-1]+P[i0])/2):0, to=i1<P.length-1?Math.floor((P[i1]+P[i1+1])/2)+1:len;
  const bases=live.filter(c=>c.b!=='-'), seq=bases.map(c=>c.b), qual=bases.map(c=>c.q), peaks=bases.map(c=>c.i>=0?P[c.i]-from:null);
  // typed-in bases have no peak of their own: spread them between their neighbours
  for(let k=0;k<peaks.length;k++) if(peaks[k]===null){let e=k;while(e<peaks.length&&peaks[e]===null)e++;
    const l=k?peaks[k-1]:0, r=e<peaks.length?peaks[e]:to-from-1; for(let j=k;j<e;j++) peaks[j]=Math.round(l+(r-l)*(j-k+1)/(e-k+1));}
  const trace={};for(const b of 'ACGT') trace[b]=v.trace[b].slice(from,to);
  const out={trace,seq,qual,peaks};
  return row.flip?revcomp(out):out;
}
// SCF version 3.00 with 16-bit samples
function writeSCF(r,comment){
  const ns=r.trace.A.length, nb=r.seq.length, text=new TextEncoder().encode(comment+'\0');
  const sOff=128, bOff=sOff+ns*8, cOff=bOff+nb*12, pOff=cOff+text.length;
  const buf=new ArrayBuffer(pOff), dv=new DataView(buf), u8=new Uint8Array(buf);
  u8.set([46,115,99,102]); // ".scf"
  [ns,sOff,nb,0,0,bOff,text.length,cOff].forEach((v,i)=>dv.setUint32(4+4*i,v));
  u8.set([51,46,48,48],36); // "3.00"
  [2,0,0,pOff].forEach((v,i)=>dv.setUint32(40+4*i,v));
  [...'ACGT'].forEach((b,ch)=>{ // each channel is stored as second differences
    let d=r.trace[b].map(x=>Math.max(0,Math.min(65535,x)));
    for(let pass=0;pass<2;pass++){let prev=0;d=d.map(x=>{const y=(x-prev)&65535;prev=x;return y;});}
    d.forEach((x,i)=>dv.setUint16(sOff+2*(ch*ns+i),x));
  });
  for(let i=0;i<nb;i++){
    dv.setUint32(bOff+4*i,Math.max(0,r.peaks[i]));
    const k='ACGT'.indexOf(r.seq[i]); if(k>=0) u8[bOff+4*nb+k*nb+i]=Math.min(255,r.qual[i]);
    u8[bOff+8*nb+i]=r.seq[i].charCodeAt(0);
  }
  u8.set(text,cOff);
  return u8;
}
// uncompressed zip, so that many reads make one download
function zipStore(files){
  const crc=d=>{let c=~0;for(const x of d){c^=x;for(let k=0;k<8;k++)c=(c>>>1)^(0xEDB88320&-(c&1));}return (~c)>>>0;};
  const le=(n,v)=>Array.from({length:n},(_,i)=>(v>>>8*i)&255), parts=[], dir=[]; let at=0;
  for(const f of files){
    const name=new TextEncoder().encode(f.name), meta=[...le(2,0x800),...le(2,0),...le(2,0),...le(2,33),...le(4,crc(f.data)),...le(4,f.data.length),...le(4,f.data.length),...le(2,name.length),...le(2,0)];
    const head=new Uint8Array([80,75,3,4,...le(2,20),...meta]);
    dir.push(new Uint8Array([80,75,1,2,...le(2,20),...le(2,20),...meta,...le(2,0),...le(2,0),...le(2,0),...le(4,0),...le(4,at)]),name);
    parts.push(head,name,f.data); at+=head.length+name.length+f.data.length;
  }
  const size=dir.reduce((s,x)=>s+x.length,0);
  parts.push(...dir,new Uint8Array([80,75,5,6,0,0,0,0,...le(2,files.length),...le(2,files.length),...le(4,size),...le(4,at),0,0]));
  const out=new Uint8Array(parts.reduce((s,x)=>s+x.length,0));let o=0;for(const p of parts){out.set(p,o);o+=p.length;}
  return out;
}
if(typeof module!=='undefined') module.exports={rowToRead,writeSCF,zipStore,matchEnzymes,siteText,ENZYMES,pickEnzymes,findSites,parsePrimers,findPrimer,addOverhangs,trimCells,keptRange,parseAB1,parsePHD,revcomp,mottTrim,align,consensusColumn,assemble,IUPAC,COMP};
