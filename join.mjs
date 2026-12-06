import {middleSolver} from './middle.mjs';
import {buildJoint} from './joint.mjs';
// Meet two short unrestricted words in the phase-two subgroup H. For a
// scrambled cube C, the phase-one coordinate identifies the coset H*C.
// If coord(P*C*A) == coord(W), then P*C*A*W^-1 is in H. A solution is
// A W^-1 M P, where M solves that residual using only subgroup moves.
import { Cube } from './cube.mjs';
import { actions, T, NEXT1, IN_MOVES2 } from './coordinates.mjs';

const TWISTS = 2187, SLICES = 495;
const keyOf = (f, t, s) => 1 + (f * SLICES + s) * TWISTS + t;
const inverseMove = m => m - 2 * (m % 3) + 2;
const wordLength = word => ((31 - Math.clz32(word)) / 5) | 0;

function unpack(word, inverse) {
  const moves = [];
  while (word > 1) {
    const m = word & 31;
    moves.push(inverse ? inverseMove(m) : m);
    word >>>= 5;
  }
  return inverse ? moves : moves.reverse();
}

export function createJoinSearch() {
  const {labels,twistSym,withinSeven,withinEight}=buildJoint(9);
  const middleSearch=middleSolver();
  const keys = new Uint32Array(1 << 21);
  const heads = new Uint32Array(keys.length);
  const shortest = new Uint8Array(keys.length);
  // Six turns take 30 bits after a leading 1. Keep every word in a coset:
  // their permutations can give different middle lengths.
  const words = new Uint32Array(4000000), links = new Uint32Array(words.length);
  const perm = new Uint8Array(words.length * 20);
  const turns = Array.from({length: 18}, (_, m) => {
    const c = new Cube().turn(m);
    return c.cp.concat(c.ep.map(e => e + 8));
  });
  let count = 0;
  function slot(key) {
    let i = Math.imul(key ^ (key >>> 16), 0x9e3779b1) >>> 11;
    while (keys[i] && keys[i] !== key) i = (i + 1) & (keys.length - 1);
    return i;
  }
  function build(f, t, s, depth, word, last, parent, move) {
    const key = keyOf(f, t, s), i = slot(key), id = ++count;
    if (id >= words.length) throw Error('word table full');
    if (!keys[i] || shortest[i] > depth) shortest[i] = depth;
    keys[i] = key;
    links[id] = heads[i];
    words[id] = word;
    heads[i] = id;
    for (let k = 0; k < 20; k++) {
      perm[id * 20 + k] = parent ? perm[parent * 20 + turns[move][k]] : k;
    }
    if (depth === 6) return;
    for (const m of NEXT1[last]) {
      if (!depth && IN_MOVES2[m]) continue;
      build(T.flip[f * 18 + m], T.twist[t * 18 + m], T.sliceMove[s * 18 + m],
        depth + 1, word * 32 + m, (m / 3) | 0, id, m);
    }
  }
  build(0, 0, 0, 0, 1, 6, 0, 0);

  // Store a coset's words contiguously, shortest first. The extended
  // searches can then skip entire ranges of inadmissible word lengths.
  const begins=new Uint32Array(keys.length+1), firstSix=new Uint32Array(keys.length);
  const records=new Uint32Array(count), bins=new Uint32Array(7);
  let end=0;
  for(let i=0;i<keys.length;i++){
    begins[i]=end;
    if(!heads[i]) continue;
    bins.fill(0);
    for(let id=heads[i];id;id=links[id]) bins[wordLength(words[id])]++;
    for(let len=0;len<=6;len++){
      const start=end;
      end+=bins[len];
      bins[len]=start;
    }
    firstSix[i]=bins[6];
    for(let id=heads[i];id;id=links[id]){
      const w=words[id],len=wordLength(w),face=(w&31)/3|0;
      records[bins[len]++]=(id<<6)|(face<<3)|len;
    }
  }
  begins[keys.length]=end;
  // Group by flip and slice so that every compatible twist shares a row lookup.
  const rows = new Uint32Array(495*2048 + 1);
  for(const key of keys) if(key) rows[1+Math.floor((key-1)/TWISTS)]++;
  for(let i=1;i<rows.length;i++) rows[i]+=rows[i-1];
  const cursors=rows.slice();
  const row5 = new Uint32Array(rows.length);
  const entries=new Uint32Array(rows[rows.length-1]);
  for(let i=0;i<keys.length;i++) if(keys[i]) {
    const k=keys[i]-1;
    entries[cursors[Math.floor(k/TWISTS)]++]=i;
  }
  // Put short left words first in each row.
  for(let fs=0;fs+1<rows.length;fs++){
    let h=rows[fs];
    for(let k=h;k<rows[fs+1];k++) if(shortest[entries[k]]<=5){
      const tmp=entries[h];entries[h++]=entries[k];entries[k]=tmp;
    }
    row5[fs]=h;
  }
  // Store row-local metadata together. Most rows have very few six-turn
  // coordinates, so two 32-bit signatures cheaply reject nonmembers.
  const metadata=new Uint16Array(entries.length);
  const six=new Uint32Array(2*(rows.length-1));
  for(let fs=0;fs+1<rows.length;fs++) for(let j=rows[fs];j<rows[fs+1];j++){
    const i=entries[j], t=(keys[i]-1)%TWISTS;
    metadata[j]=(shortest[i]<<12)|t;
    six[2*fs+((t>>>5)&1)] |= 1<<(t&31);
  }
  return function search(cube, incumbent, inverse, extended, target=-1) {
    const {flip,twist,slice}=actions(cube);
    const fallback=extended<0;
    const oneSided=extended===3 || fallback;
    const prefix = [], residual = new Cube();
    // Keep the permutation at the last matched prefix. Adjacent matches in
    // depth-first order share its ancestors. Orientations are known at a hit.
    const changes=new Int8Array(10).fill(-1);
    const product=Array.from({length:11},()=>new Uint8Array(20));
    product[0].set(cube.cp);
    for(let k=0;k<12;k++) product[0][8+k]=cube.ep[k]+8;
    let valid=0;
    function prefixPermutation(depth){
      let d=0;
      while(d<depth && d<valid && changes[d]===prefix[d]) d++;
      for(;d<depth;d++){
        const m=prefix[d], step=turns[m], prev=product[d], next=product[d+1];
        changes[d]=m;
        for(let k=0;k<20;k++) next[k]=prev[step[k]];
      }
      valid=depth;
      return product[depth];
    }
    let best = null, finished=false;
    // A near-subgroup state can make many dictionary words hit the same row.
    // Count both expansions and word pairs to bound these optional passes.
    let pairsLeft=[1600000,350000,15000000,950000][extended] ?? Infinity;
    let nodesLeft=[16000,22000,850000,350000][extended] ?? Infinity;
    function match(i, j, depth, last) {
      const partial = prefixPermutation(depth);
      const leftStart=extended===1?firstSix[i]:begins[i];
      const leftEnd=oneSided?leftStart+1:extended===2?firstSix[i]:begins[i+1];
      for(let ai=depth?firstSix[j]:begins[j];ai<begins[j+1];ai++){
        const record=records[ai],a=record>>>6,tail=record&7,face=(record>>>3)&7;
        if(depth && (face===last || face===last-3)) continue;
        const maxLeft=outerLimit-depth-tail;
        for(let pi=leftStart;pi<leftEnd;pi++){
          const item=records[pi],left=item&7,p=item>>>6;
          if(left>maxLeft) break;
          if(--pairsLeft<=0){finished=true;return;}
          const outer=tail+depth+left;
          if((extended===1 && outer!==13) || (extended===2 && outer<13)) continue;
          const room = incumbent - outer - 1;
          if (room < 0) continue;
          // Membership in H guarantees zero orientations. Compose just the
          // permutations, writing the result through W to apply its inverse.
          for (let k = 0; k < 8; k++) residual.cp[perm[a * 20 + k]] = perm[p * 20 + partial[k]];
          const midLimit=Math.min(fallback?18:9,room);
          const corner=middleSearch.corner(residual.cp,midLimit);
          if(corner<0) continue;
          for (let k = 0; k < 12; k++) residual.ep[perm[a * 20 + 8 + k] - 8] = perm[p * 20 + partial[8+k]] - 8;
          const middle = middleSearch(corner,residual.ep,midLimit);
          if (middle) {
            best = prefix.slice(0, depth).concat(unpack(words[a], true), middle, unpack(words[p], false));
            incumbent = best.length;
            if(fallback || incumbent<=target){finished=true;return;}
          }
        }
      }
    }
    const outerLimit = oneSided ? 13 : 12+extended;
    function extend(i, f, t, s, depth, limit, last) {
      if(finished || --nodesLeft<=0){finished=true;return;}
      if (depth || fallback || (!inverse && !extended)) {
        const fs=f*SLICES+s;
        if(six[fs*2+((t>>>5)&1)] & (1<<(t&31))){
          const j=slot(keyOf(f,t,s));
          if(keys[j]) match(i,j,depth,last);
        }
      }
      if(depth===limit || finished) return;
      const remaining=limit-depth-1;
      for(const m of NEXT1[last]){
        if(finished) return;
        const ft=T.flip[f*18+m],st=T.sliceMove[s*18+m],tt=T.twist[t*18+m];
        const fs=ft*SLICES+st;
        if(remaining===0){
          if(!(six[fs*2+((tt>>>5)&1)] & (1<<(tt&31)))) continue;
          const j=slot(keyOf(ft,tt,st));
          if(keys[j]){prefix[depth]=m;match(i,j,depth+1,(m/3)|0);}
        }else{
          if(remaining<3){
            const frame=labels[fs], symTwist=twistSym[(frame&15)*TWISTS+tt];
            const bit=(frame>>>4)*69+(symTwist>>>5);
            if(!((remaining===1?withinSeven:withinEight)[bit] & (1<<(symTwist&31)))) continue;
          }
          prefix[depth]=m;
          extend(i,ft,tt,st,depth+1,limit,(m/3)|0);
        }
      }
    }
    if(oneSided){
      const first=fallback?0:7, last=fallback?6:7;
      for(let d=first;d<=last && !best;d++) extend(slot(1),flip[0],twist[0],slice[0],0,d,6);
      return best;
    }
    for(let f=0;f<2048;f++) for(let s=0;s<SLICES;s++) {
      if(finished) return best;
      const fs=f*SLICES+s;
      const end=extended===2 ? row5[fs] : rows[fs+1];
      if(rows[fs]===end) continue;
      const ft=flip[f], st=slice[s], frame=labels[ft*SLICES+st];
      const row=(frame>>>4)*69, sym=(frame&15)*TWISTS, targetFS=ft*SLICES+st;
      for(let j=rows[fs];j<end;j++) {
        if(finished) return best;
        const info=metadata[j], tt=twist[info&4095];
        const limit=extended===1 ? 1 : Math.min(extended===2 ? 4 : 3,outerLimit-(info>>>12)-6);
        if(!limit){
          if(inverse || !(six[targetFS*2+((tt>>>5)&1)] & (1<<(tt&31)))) continue;
          const k=slot(keyOf(ft,tt,st));
          if(keys[k]) match(entries[j],k,0,6);
          continue;
        }
        if(limit<3){
          const v=twistSym[sym+tt];
          if(!((limit===1?withinSeven:withinEight)[row+(v>>>5)] & (1<<(v&31)))) continue;
        }
        extend(entries[j],ft,tt,st,0,limit,6);
      }
    }
    return best;
  };
}
