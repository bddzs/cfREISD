import {audit,decodePositions,unpack} from './audit.mjs';
async function checked(path){const response=await fetch(path);if(!response.ok)throw Error('Reference unavailable: '+path);return response;}
self.onmessage=async({data:{file,assembly,depth,minSites}})=>{
  try{
    if(!['hg38','mm10'].includes(assembly))throw Error('Unknown assembly.');
    const base='/validation/reference/'+assembly+'/';
    const [meta,regions]=await Promise.all(['meta.json','regions.json'].map(async n=>(await checked(base+n)).json()));
    async function positions(c){
      const bytes=await unpack((await checked(base+c+'.bin.gz')).body);
      return decodePositions(bytes,meta.chromosomes[c].cpg,meta.chromosomes[c].length);
    }
    const head=new Uint8Array(await file.slice(0,2).arrayBuffer());
    const data=head[0]===31&&head[1]===139?file.stream().pipeThrough(new DecompressionStream('gzip')):file.stream();
    const result=await audit(data,meta,regions,positions,depth,minSites,chrom=>postMessage({chrom}));
    postMessage({result});
  }catch(e){postMessage({error:e.message});}
};
