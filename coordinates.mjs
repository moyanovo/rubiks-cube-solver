// Phase-one coordinates for right multiplication of a cubie state.
import { Cube } from './cube.mjs';

const moves = Array.from({ length: 18 }, (_, m) => m);
export const IN_MOVES2 = Uint8Array.from(moves, m => ((m / 3) | 0) % 3 === 0 || m % 3 === 1);
export const NEXT1 = Array.from({ length: 7 }, (_, last) => Uint8Array.from(moves.filter(m => {
  const face = (m / 3) | 0;
  return last === 6 || (face !== last && face !== last - 3);
})));

// A slice coordinate records which four slots contain the equatorial edges.
// Slots 8 through 11 are the solved slice, which must have coordinate zero.
const solvedSlice = 0xf00;
const sliceMasks = [solvedSlice];
const sliceIndex = new Uint16Array(4096);
for (let mask = 1; mask < solvedSlice; mask++) {
  let count = 0;
  for (let bits = mask; bits; bits &= bits - 1) count++;
  if (count === 4) {
    sliceIndex[mask] = sliceMasks.length;
    sliceMasks.push(mask);
  }
}

function orientationAction(cube, corners) {
  const base = corners ? 3 : 2;
  const permutation = corners ? cube.cp : cube.ep;
  const delta = corners ? cube.co : cube.eo;
  const last = permutation.length - 1;
  const digits = new Uint8Array(last + 1);
  const result = new Uint16Array(base ** last);

  for (let coordinate = 0; coordinate < result.length; coordinate++) {
    let value = coordinate, sum = 0;
    for (let j = last - 1; j >= 0; j--) {
      digits[j] = value % base;
      sum += digits[j];
      value = (value / base) | 0;
    }
    digits[last] = (base - sum % base) % base;
    let next = 0;
    for (let j = 0; j < last; j++) next = next * base + (digits[permutation[j]] + delta[j]) % base;
    result[coordinate] = next;
  }
  return result;
}

export function actions(cube) {
  const slice = new Uint16Array(sliceMasks.length);
  for (let s = 0; s < slice.length; s++) {
    let moved = 0;
    for (let j = 0; j < 12; j++) moved |= ((sliceMasks[s] >>> cube.ep[j]) & 1) << j;
    slice[s] = sliceIndex[moved];
  }
  return { flip: orientationAction(cube, false), twist: orientationAction(cube, true), slice };
}

export const T = {
  flip: new Uint16Array(2048 * 18),
  twist: new Uint16Array(2187 * 18),
  sliceMove: new Uint16Array(495 * 18)
};
for (const m of moves) {
  const { flip, twist, slice } = actions(new Cube().turn(m));
  for (let i = 0; i < flip.length; i++) T.flip[i * 18 + m] = flip[i];
  for (let i = 0; i < twist.length; i++) T.twist[i * 18 + m] = twist[i];
  for (let i = 0; i < slice.length; i++) T.sliceMove[i * 18 + m] = slice[i];
}
