// Phase-one distance modulo the 16 symmetries preserving the U/D axis.
// A spanning tree lifts each face permutation to a permutation of the coordinates.
import {T} from './coordinates.mjs';
import {allRotations, rotationFaceMap} from './rotate.mjs';

const TWISTS = 2187, SLICES = 495, SYMS = 16;

function symmetryMoves() {
  const maps = [];
  for (const rot of allRotations()) {
    const faces = rotationFaceMap(rot);
    if (faces[0] % 3 !== 0) continue;
    for (let mirror = 0; mirror < 2; mirror++) {
      // Central inversion commutes with rotations and reverses turn handedness.
      maps.push(Array.from({length:18}, (_,m) =>
        (mirror ? (faces[(m/3)|0]+3)%6 : faces[(m/3)|0])*3 + (mirror ? 2-m%3 : m%3)));
    }
  }
  return maps;
}

function coordinateTree(size, step) {
  const order = new Uint32Array(size), parent = new Uint32Array(size);
  const via = new Uint8Array(size).fill(255);
  let count=1;
  via[0]=0;
  for(let i=0;i<count;i++){
    const x=order[i];
    for(let m=0;m<18;m++){
      const y=step(x,m);
      if(via[y]!==255) continue;
      parent[y]=x; via[y]=m; order[count++]=y;
    }
  }
  if(count!==size) throw Error('incomplete coordinate tree');
  return moves=>{
    const map=new Uint32Array(size);
    for(let i=1;i<count;i++){
      const x=order[i];
      map[x]=step(map[parent[x]],moves[via[x]]);
    }
    return map;
  };
}

export function buildJoint(cap=9) {
  const fsStep=(x,m)=>T.flip[((x/SLICES)|0)*18+m]*SLICES+T.sliceMove[(x%SLICES)*18+m];
  const fsSize=2048*SLICES;
  const fsTree=coordinateTree(fsSize,fsStep);
  const tTree=coordinateTree(TWISTS,(x,m)=>T.twist[x*18+m]);
  const symMoves=symmetryMoves();
  const twistSym=new Uint16Array(SYMS*TWISTS);
  const labels=new Uint32Array(fsSize).fill(0xffffffff);
  const representatives=[], stabilizers=[];
  const maps=symMoves.map((moves,s)=>{
    twistSym.set(tTree(moves),s*TWISTS);
    return fsTree(moves);
  });
  // Store the symmetry taking the raw coordinate back to its representative.
  const inverses=symMoves.map(a=>symMoves.findIndex(b=>a.every((m,i)=>b[m]===i)));
  for(let x=0;x<fsSize;x++){
    if(labels[x]!==0xffffffff) continue;
    const id=representatives.length;
    representatives.push(x);
    let mask=0;
    for(let s=0;s<SYMS;s++){
      const y=maps[s][x];
      labels[y]=id*SYMS+inverses[s];
      if(y===x) mask|=1<<s;
    }
    stabilizers.push(mask & ~1);
  }
  maps.length=0;
  const n=representatives.length;
  const rowNext=new Uint32Array(n*18);
  for(let r=0;r<n;r++) for(let m=0;m<18;m++) rowNext[r*18+m]=labels[fsStep(representatives[r],m)];
  const dist=new Uint8Array(n*TWISTS);
  // Zero means unvisited. A nonzero value stores the exact distance plus one.
  dist[0]=1;
  const childTwist=new Uint16Array(18*SYMS*TWISTS);
  for(let m=0;m<18;m++) for(let s=0;s<SYMS;s++) for(let t=0;t<TWISTS;t++)
    childTwist[(m*SYMS+s)*TWISTS+t]=twistSym[s*TWISTS+T.twist[t*18+m]];
  for(let level=1;level<cap;level++){
    for(let r=0;r<n;r++){
      const start=r*TWISTS;
      for(let t=0;t<TWISTS;t++){
        if(dist[start+t]!==level) continue;
        for(let m=0;m<18;m++){
          const edge=rowNext[r*18+m], nr=edge>>>4;
          const nt=childTwist[(m*SYMS+(edge&15))*TWISTS+t], k=nr*TWISTS+nt;
          if(dist[k]) continue;
          dist[k]=level+1;
          let extra=stabilizers[nr];
          while(extra){
            const b=extra & -extra;
            dist[nr*TWISTS+twistSym[(31-Math.clz32(b))*TWISTS+nt]]=level+1;
            extra^=b;
          }
        }
      }
    }
  }
  // Each row occupies 69 words. Padding the final word avoids divisions
  // when all twists in a row are checked against the same depth limit.
  const withinSeven=new Uint32Array(n*69),withinEight=new Uint32Array(n*69);
  for(let r=0;r<n;r++) for(let t=0;t<TWISTS;t++){
    const d=dist[r*TWISTS+t];
    if(!d) continue;
    const i=r*69+(t>>>5), b=1<<(t&31);
    withinEight[i]|=b;
    if(d<=8) withinSeven[i]|=b;
  }
  return {labels,twistSym,withinSeven,withinEight};
}
