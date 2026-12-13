'use strict';

/** Strict component-wise delta for nonempty, equally sized 3D coordinates. */
function maxCoordinateDelta(a, b, expectedRows) {
  if (!Array.isArray(a) || !Array.isArray(b) || a.length === 0 || a.length !== b.length
      || (expectedRows !== undefined && a.length !== expectedRows)) {
    throw new Error('coordinate row count mismatch or empty');
  }
  let delta = 0;
  for (let i = 0; i < a.length; i++) {
    if (!Array.isArray(a[i]) || !Array.isArray(b[i]) || a[i].length !== 3 || b[i].length !== 3) {
      throw new Error('coordinate row must have three components');
    }
    for (let k = 0; k < 3; k++) {
      if (!Number.isFinite(a[i][k]) || !Number.isFinite(b[i][k])) throw new Error('non-finite coordinate');
      const component = Math.abs(a[i][k] - b[i][k]);
      if (!Number.isFinite(component)) throw new Error('coordinate difference overflow');
      delta = Math.max(delta, component);
    }
  }
  return delta;
}
module.exports = { maxCoordinateDelta };
