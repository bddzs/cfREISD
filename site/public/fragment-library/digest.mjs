export function parseFragments(text){
  return text.trimEnd().split('\n').map(line=>{
    const [chr,s,e,seq,left="",right=""]=line.split('\t'),start=Number(s),end=Number(e);
    if(!seq||!Number.isSafeInteger(start)||!Number.isSafeInteger(end)||start<0||end<=start||seq.length!==end-start)throw Error('Invalid fragment record.');
    return {chr,start,end,seq,left,right};
  });
}
export function positions(seq,motif){
  const site=motif.replace('^',''),offset=motif.indexOf('^'),cuts=[];
  for(let i=seq.indexOf(site);i!==-1;i=seq.indexOf(site,i+1))cuts.push(i+offset);
  return cuts;
}
export function compare(records,enzymes,pairs,lo,hi,ends){
  const candidates=enzymes.map((e,i)=>({name:e[0],idx:[i]}));
  if(pairs)enzymes.forEach((e,i)=>enzymes.slice(i+1).forEach((f,j)=>candidates.push({name:e[0]+'+'+f[0],idx:[i,i+j+1]})));
  const prepared=records.map(r=>({...r,cuts:enzymes.map(e=>{
    const left=r.left||'',right=r.right||'',span=left+r.seq+right;
    const cuts=positions(r.seq,e[1]).filter(p=>p>0&&p<r.seq.length);
    return [...cuts,...positions(span,e[1]).map(p=>p-left.length).filter(p=>p===0||p===r.seq.length)];
  }),cpg:positions(r.seq,'^CG')}));
  return candidates.map(({name,idx})=>{
    const byChr=new Map(),covered=new Set();let retained=0,bases=0;
    for(const r of prepared){
      const cuts=new Set(idx.flatMap(i=>r.cuts[i]));
      const limits=[...new Set([0,...cuts,r.seq.length])].sort((a,b)=>a-b);
      for(let i=1;i<limits.length;i++){
        const a=limits[i-1],b=limits[i];
        if(Number(cuts.has(a))+Number(cuts.has(b))<ends||b-a<lo||b-a>hi)continue;
        retained++;
        if(!byChr.has(r.chr))byChr.set(r.chr,[]);
        byChr.get(r.chr).push([r.start+a,r.start+b]);
        for(const p of r.cpg)if(p>=a&&p+2<=b)covered.add(r.chr+':'+(r.start+p));
      }
    }
    for(const intervals of byChr.values()){
      let stop=-1;
      for(const [a,b] of intervals.sort((l,r)=>l[0]-r[0])){bases+=Math.max(0,b-Math.max(a,stop));stop=Math.max(stop,b);}
    }
    return [name,retained,covered.size,bases];
  }).sort((a,b)=>b[2]-a[2]||b[3]-a[3]||a[0].localeCompare(b[0]));
}
