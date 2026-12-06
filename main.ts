// Deterministic two-phase search and coset matching in three subgroup orientations.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { createJoinSearch } from './join.mjs';
import { allRotations, rotateFacelets, rotationFaceMap, mapMovesBack } from './rotate.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

/** The inverse of a cube (cubie form): inverse permutation, orientation fixed. */
function invertCube(c) {
  const inv = new Cube();
  for (let to = 0; to < 8; to++) {
    let i = 0;
    while (c.cp[i] !== to) i++;
    inv.cp[to] = i;
    inv.co[to] = (3 - c.co[i]) % 3;
  }
  for (let to = 0; to < 12; to++) {
    let i = 0;
    while (c.ep[i] !== to) i++;
    inv.ep[to] = i;
    inv.eo[to] = c.eo[i];
  }
  return inv;
}

/** Invert a move list: reverse order, invert each move (quarter<->counter, half stays). */
function invertMoves(moves) {
  const out = [];
  for (let k = moves.length - 1; k >= 0; k--) {
    const m = moves[k];
    const face = (m / 3) | 0;
    const pow = m % 3;
    out.push(face * 3 + (pow === 0 ? 2 : pow === 2 ? 0 : 1));
  }
  return out;
}

const rotation = allRotations();
const frames = [rotation[0], rotation[1], rotation.find(r => rotationFaceMap(r)[0] % 3 === 1)];
const searchJoin = createJoinSearch();
const cases = readdirSync(I).sort().map(id => {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const cube = Cube.fromFacelets(facelets);
  if (!cube) throw new Error(`${id}/cube.txt names no cube`);
  const best = searchJoin(cube, 32, false, -1);
  if (!best) throw new Error(`${id}: no fallback solution`);

  const variants = [];
  for (const frame of frames) {
    const rotated = Cube.fromFacelets(rotateFacelets(facelets, frame));
    const faceMap = rotationFaceMap(frame);
    variants.push([rotated, moves => mapMovesBack(moves, faceMap)]);
    variants.push([invertCube(rotated), moves => mapMovesBack(invertMoves(moves), faceMap)]);
  }
  return { id, cube, variants, best };
});

// Give each cube one orientation before spending a second pass on another.
// Within a round, the longest incumbent has priority.
function runStage(mode, target, allowance) {
  const order = cases.slice().sort((a, b) => b.best.length - a.best.length);
  for (let i = 0; i < 6; i++) {
    for (const item of order) {
      if (item.best.length <= target) continue;
      if (allowance-- <= 0) return;
      const [state, back] = item.variants[i];
      // Finish this orientation if it just meets the target. It can still
      // find a shorter answer without paying for a new orientation pass.
      const solution = searchJoin(state, Math.min(21, item.best.length), i % 2 === 1, mode, target - 1);
      if (solution) item.best = back(solution);
    }
  }
}
runStage(0, 15, 6 * cases.length);
runStage(1, 17, 36);
runStage(3, 17, 30);
runStage(2, 18, 8);

// Keep either endpoint and re-solve the shorter residual. The inverse
// exchanges the two endpoints without changing half-turn distance.
const refine = cases.filter(item => item.best.length >= 18)
  .sort((a, b) => b.best.length - a.best.length)
  .map(item => {
    const first = [item.best[0], invertMoves(item.best)[0]];
    const forward = item.cube.clone().turn(first[0]);
    const backward = invertCube(item.cube).turn(first[1]);
    return { item, first, text: [forward.toFacelets(), backward.toFacelets()] };
  });

let probes = 0;
for (let i = 0; i < 6 && probes < 24; i++) {
  const side = i % 2, frame = frames[i >> 1];
  for (const { item, first, text } of refine) {
    if (probes >= 24) break;
    if (item.best.length <= 17) continue;
    probes++;
    const state = Cube.fromFacelets(rotateFacelets(text[side], frame));
    const tail = searchJoin(state, item.best.length - 1, false, 3, 16);
    if (tail) {
      const path = [first[side], ...mapMovesBack(tail, rotationFaceMap(frame))];
      item.best = side ? invertMoves(path) : path;
    }
  }
}

for (const { id, best } of cases) {
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), best.map(moveName).join(' ') + '\n');
}
