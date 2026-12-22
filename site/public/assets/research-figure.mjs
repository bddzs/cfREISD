const esc=v=>String(v).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'}[c]));
function save(name,blob){const url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
export function chartMarkup(title,subtitle,rows,axisMax){
  if(!rows.length)throw Error('Run an analysis first.');
  const max=Math.max(axisMax||1,...rows.map(r=>Number(r[1]))),width=1060,height=130+36*rows.length;
  const bars=rows.map(([name,n],i)=>{
    if(!Number.isFinite(+n)||n<0)throw Error('Invalid figure value.');
    const y=99+36*i;
    return '<text x="24" y="'+(y+15)+'">'+esc(name)+'</text><rect x="410" y="'+y+'" width="510" height="19" rx="3" fill="#e5eee8"/><rect x="410" y="'+y+'" width="'+(510*n/max)+'" height="19" rx="3" fill="#24745b"/><text x="1030" text-anchor="end" y="'+(y+15)+'">'+esc(Number(n).toLocaleString('en-US',{maximumFractionDigits:3}))+'</text>';
  }).join('');
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'" role="img"><title>'+esc(title)+'</title><desc>'+esc(subtitle)+'</desc><rect width="100%" height="100%" fill="#ffffff"/><g font-family="Arial, sans-serif" fill="#15392d" font-size="16"><text x="24" y="35" font-size="26" font-weight="bold">'+esc(title)+'</text><text x="24" y="66" font-size="15">'+esc(subtitle)+'</text>'+bars+'</g></svg>';
}
export function chartControls(node,getFigure){
  for(const fmt of ['SVG','PNG']){
    const b=document.createElement('button');b.className='secondary';b.textContent='Download '+fmt;b.type='button';
    b.onclick=async()=>{
      try{
        const figure=getFigure();
        const svg=figure.svg ?? chartMarkup(figure.title,figure.subtitle,figure.rows,figure.axisMax);
        const name=figure.name,blob=new Blob([svg],{type:'image/svg+xml;charset=utf-8'});
        if(fmt==='SVG'){save(name+'.svg',blob);return;}
        const img=new Image(),url=URL.createObjectURL(blob);
        try{img.src=url;await img.decode();const c=document.createElement('canvas');c.width=img.width*2;c.height=img.height*2;c.getContext('2d').drawImage(img,0,0,c.width,c.height);const png=await new Promise(res=>c.toBlob(res,'image/png'));if(!png)throw Error('PNG encoder unavailable.');save(name+'.png',png);}finally{URL.revokeObjectURL(url);}
      }catch(e){node.setAttribute('aria-label',e.message);alert(e.message);}
    };
    node.append(b);
  }
}
