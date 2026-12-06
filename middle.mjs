// Eight-piece ranks combine a four-piece combination with two local orderings.
// Each half fits in twelve bits. Two small tables then rank a permutation.
import {Cube} from './cube.mjs';

export function middleSolver(){
  const low=new Uint16Array(4096), high=new Uint8Array(4096);
  const groups=new Map(), orders=new Map();
  function half(p,a){return p[a]+8*p[a+1]+64*p[a+2]+512*p[a+3];}
  for(let a=0;a<8;a++) for(let b=0;b<8;b++) for(let c=0;c<8;c++) for(let d=0;d<8;d++){
    const mask=(1<<a)|(1<<b)|(1<<c)|(1<<d);
    if(a===b || a===c || a===d || b===c || b===d || c===d) continue;
    if(!groups.has(mask)) groups.set(mask,groups.size);
    const n=orders.get(mask)||0;
    orders.set(mask,n+1);
    const k=a+8*b+64*c+512*d;
    low[k]=groups.get(mask)*576+n*24;
    high[k]=n;
  }
  const rank=p=>low[half(p,0)]+high[half(p,4)];
  const moves=[0,1,2,4,7,9,10,11,13,16];
  const turns=moves.map(m=>new Cube().turn(m));
  const cm=new Uint16Array(40320*10), em=new Uint16Array(40320*10);
  const sm=new Uint8Array(24*10);
  const p=Array.from({length:8},(_,i)=>i), q=p.slice();
  function visit(pos){
    if(pos<8){
      for(let i=pos;i<8;i++){
        [p[pos],p[i]]=[p[i],p[pos]];visit(pos+1);[p[pos],p[i]]=[p[i],p[pos]];
      }
      return;
    }
    const k=rank(p)*10;
    for(let m=0;m<10;m++){
      const turn=turns[m];
      for(let j=0;j<8;j++) q[j]=p[turn.cp[j]];
      cm[k+m]=rank(q);
      for(let j=0;j<8;j++) q[j]=p[turn.ep[j]];
      em[k+m]=rank(q);
      if(p[0]===0 && p[1]===1 && p[2]===2 && p[3]===3){
        for(let j=0;j<4;j++) q[j]=p[turn.ep[j+8]-4]-4;
        sm[high[half(p,4)]*10+m]=high[half(q,0)];
      }
    }
  }
  visit(0);
  function pdb(table) {
    const dist=new Uint8Array(40320*24).fill(255);
    let queue=new Uint32Array(dist.length), end=1;
    dist[0]=0;
    for(let j=0;j<end;j++){
      const k=queue[j], c=(k/24)|0, s=k%24;
      for(let m=0;m<10;m++){
        const x=table[c*10+m]*24+sm[s*10+m];
        if(dist[x]===255){dist[x]=dist[k]+1;queue[end++]=x;}
      }
    }
    return dist;
  }
  const cd=pdb(cm),ed=pdb(em);
  const path=[],next=moves.map((m,i)=>moves.map((n,j)=>j).filter(j=>((moves[j]/3)|0)!==((m/3)|0) && ((moves[j]/3)|0)!==((m/3)|0)-3));
  next.push(moves.map((m,i)=>i));
  function search(c,e,s,depth,last){
    if(cd[c*24+s]>depth || ed[e*24+s]>depth) return false;
    if(!depth) return true;
    for(const m of next[last]){
      if(search(cm[c*10+m],em[e*10+m],sm[s*10+m],depth-1,m)){
        path.push(moves[m]);return true;
      }
    }
    return false;
  }
  const cornerDistance=new Uint8Array(40320);
  for(let c=0;c<40320;c++){
    let min=255;
    for(let s=0;s<24;s++) min=Math.min(min,cd[c*24+s]);
    cornerDistance[c]=min;
  }
  function solve(c,ep,limit){
    const s=high[(ep[8]-8)+8*(ep[9]-8)+64*(ep[10]-8)+512*(ep[11]-8)];
    const ch=cd[c*24+s];
    if(ch>limit) return null;
    const e=rank(ep), min=Math.max(ch,ed[e*24+s]);
    for(let d=min;d<=limit;d++){
      path.length=0;
      if(search(c,e,s,d,10)) return path.slice().reverse();
    }
    return null;
  }
  solve.corner=(cp,limit)=>{
    const c=rank(cp);
    return cornerDistance[c]<=limit ? c : -1;
  };
  return solve;
}
