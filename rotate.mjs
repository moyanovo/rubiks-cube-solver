// Whole-cube rotations as facelet-string permutations (3D coordinates).
// Faces: 0=U,1=R,2=F,3=D,4=L,5=B. Facelet index s = f*9 + r*3 + c.
// Position (x,y,z) and outward normal for each slot, derived from the net in cube.mjs.
const FACES = 'URFDLB';

function slotPos(f, r, c) {
  // returns [x, y, z] of the facelet centre
  if (f === 0) return [c - 1, 1, r - 1];       // U
  if (f === 1) return [1, 1 - r, 1 - c];       // R
  if (f === 2) return [c - 1, 1 - r, 1];       // F
  if (f === 3) return [c - 1, -1, 1 - r];      // D
  if (f === 4) return [-1, 1 - r, c - 1];      // L
  return [1 - c, 1 - r, -1];                   // B
}
const NORMALS = [[0, 1, 0], [1, 0, 0], [0, 0, 1], [0, -1, 0], [-1, 0, 0], [0, 0, -1]];

// slot -> [pos, normal]
const SLOT = [];
for (let f = 0; f < 6; f++) for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) {
  SLOT.push([slotPos(f, r, c), NORMALS[f]]);
}
// (pos,normal) -> slot index
const SLOT_BY_PN = new Map();
for (let s = 0; s < 54; s++) SLOT_BY_PN.set(SLOT[s][0].join(',') + '|' + SLOT[s][1].join(','), s);

function matVec(M, v) {
  return [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2], M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]];
}
function matMul(A, B) {
  const C = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++) C[i][j] += A[i][k] * B[k][j];
  return C;
}
function matTranspose(M) {
  return [[M[0][0], M[1][0], M[2][0]], [M[0][1], M[1][1], M[2][1]], [M[0][2], M[1][2], M[2][2]]];
}
function matKey(M) { return M.flat().join(','); }

// Generators: Rx = +90 deg about +X (U->F), Ry = +90 deg about +Y (F->R).
const RX = [[1, 0, 0], [0, 0, -1], [0, 1, 0]];
const RY = [[0, 0, 1], [0, 1, 0], [-1, 0, 0]];

/** All 24 rotation matrices of the cube, by BFS from identity over RX, RY. */
export function allRotations() {
  const seen = new Map();
  const queue = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
  seen.set(matKey(queue[0]), queue[0]);
  while (queue.length) {
    const M = queue.shift();
    for (const G of [RX, RY]) {
      const N = matMul(G, M);
      const k = matKey(N);
      if (!seen.has(k)) { seen.set(k, N); queue.push(N); }
    }
  }
  return [...seen.values()];
}

/** Facelet permutation for rotation M: newString[s'] = oldString[perm[s']]. */
export function rotationPerm(M) {
  const Mt = matTranspose(M); // inverse (orthogonal)
  const perm = new Array(54);
  for (let s2 = 0; s2 < 54; s2++) {
    const [q, n] = SLOT[s2];
    const p = matVec(Mt, q);
    const np = matVec(Mt, n);
    const s = SLOT_BY_PN.get(p.join(',') + '|' + np.join(','));
    if (s === undefined) throw new Error('rotation: no slot for ' + p + ' ' + np);
    perm[s2] = s;
  }
  return perm;
}

/** Rotate a 54-char facelet string by rotation matrix M.
 * Two parts: permute sticker positions, AND relabel colors (a sticker of color
 * C becomes the face C maps to under M), so the result stays in canonical
 * orientation (each face's centre matches the face) and parses as a cube. */
export function rotateFacelets(s, M) {
  const perm = rotationPerm(M);
  // Color relabel: old face f (normal n_f) moves to the face with normal M*n_f.
  const relabel = new Array(6);
  for (let f = 0; f < 6; f++) {
    const n2 = matVec(M, NORMALS[f]);
    relabel[f] = NORMALS.findIndex((n) => n[0] === n2[0] && n[1] === n2[1] && n[2] === n2[2]);
  }
  let out = '';
  for (let i = 0; i < 54; i++) {
    const oldFace = FACES.indexOf(s[perm[i]]);
    out += FACES[relabel[oldFace]];
  }
  return out;
}

/**
 * Face map for mapping a move back: for rotation M, a move on face g in the
 * rotated frame is a move on face faceMap[g] in the original frame (same power;
 * proper rotations preserve clockwise-ness).
 * faceMap[g] = the original face whose normal maps to g's normal under M.
 */
export function rotationFaceMap(M) {
  const map = new Array(6);
  for (let g = 0; g < 6; g++) {
    const nOrig = matVec(matTranspose(M), NORMALS[g]);
    map[g] = NORMALS.findIndex((n) => n[0] === nOrig[0] && n[1] === nOrig[1] && n[2] === nOrig[2]);
  }
  return map;
}

/** Map a move list through the inverse rotation (faceMap maps rotated face -> original face). */
export function mapMovesBack(moves, faceMap) {
  return moves.map((m) => {
    const face = (m / 3) | 0;
    const pow = m % 3;
    return faceMap[face] * 3 + pow;
  });
}
