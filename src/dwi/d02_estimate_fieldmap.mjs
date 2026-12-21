// d02_estimate_fieldmap.mjs — Synb0-DisCo's field for one b0, with Neurodesk's port
// (@neurodesk/sdc, src/synb0/). Called by d02_estimate_fieldmap.sh on the
// synb0 route.
//
// Usage: node d02_estimate_fieldmap.mjs <b0.nii.gz> <t1.nii.gz> <pe_vector> <readout_s> <threads> <out_dir>
//        node d02_estimate_fieldmap.mjs --check     (the port and its models load)
//
//   <b0>       one b0 volume of the series (d01's b0_main)
//   <t1>       the T1, already N4-corrected and denoised (anat_prepare_t1.sh's
//              t1_n4_denoise): the port's own N4 is skipped, and MindGrab
//              makes its brain mask
//   <pe_vector> acqparams.txt row 1's phase-encoding vector, e.g. "0 -1 0"
//   <readout>  total readout time in seconds, the value of acqparams.txt row 1
//   <threads>  threads for ONNX Runtime and MindGrab, used as given
//   <out_dir>  an existing folder; gets
//                field_hz.nii.gz       the field in Hz, on the b0's grid
//                synb0_b0.nii.gz       the synthetic undistorted b0
//                b0_corrected.nii.gz   the b0 unwarped with the field
//                t1_mask_mindgrab.nii.gz  the T1 brain mask the port used
//                synb0.json            registration check and provenance
//
// eddy reads the phase-encoding vector along FSL's axes, which count x from
// the other end when the b0's affine has a positive determinant. The port
// reads its direction along the voxel axes. So the direction given to the
// port is the vector on the voxel axes (x reversed for such an affine), and
// eddy then applies the field the way the port estimated it.
//
// NM_SYNB0_DIR holds the port (sdc/, a pnpm deploy of @neurodesk/sdc) and
// its model files (models/), as container/build.sh assembles them. The model
// files are read from there only, never downloaded, and each must match the
// SHA-256 the port pins.

import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { gzipSync } from 'node:zlib';

const root = process.env.NM_SYNB0_DIR;
if (!root) {
  console.error('Error: NM_SYNB0_DIR is not set (the folder with sdc/ and models/).');
  process.exit(2);
}
const sdc = pathToFileURL(`${resolve(root, 'sdc')}/`);
const { correctSynb0 } = await import(new URL('src/synb0/pipeline.js', sdc).href);
const { nodeRuntime, readAssets } = await import(new URL('src/synb0/node.js', sdc).href);
const { readImage } = await import(new URL('src/syn/nifti.js', sdc).href);

// --check: the port loads, every model file matches its pinned SHA-256, and
// ONNX Runtime opens one fold (the container's build test).
if (process.argv[2] === '--check') {
  const assets = await readAssets({ directory: resolve(root, 'models'), offline: true });
  const ort = await import(new URL('node_modules/onnxruntime-node/dist/index.js', sdc).href);
  const session = await ort.InferenceSession.create(assets['fold1.onnx'], { intraOpNumThreads: 1 });
  await session.release();
  await import(new URL('node_modules/@neurodesk/node-drivers/src/mindgrab.js', sdc).href);
  console.log(`Synb0-DisCo: ${Object.keys(assets).length} model files verified; ONNX Runtime and MindGrab load.`);
  process.exit(0);
}

const [b0Path, t1Path, peVector, readoutText, threadsText, outDir] = process.argv.slice(2);
if (!outDir) {
  console.error('Usage: node d02_estimate_fieldmap.mjs <b0> <t1> <pe_vector> <readout_s> <threads> <out_dir>');
  console.error('       node d02_estimate_fieldmap.mjs --check');
  process.exit(2);
}
const readout = Number(readoutText);
const threads = Number(threadsText);
const vector = peVector.trim().split(/\s+/).map(Number);
const axis = vector.findIndex((v) => v !== 0);
if (vector.length !== 3 || axis < 0 || vector.filter((v) => v !== 0).length !== 1 || Math.abs(vector[axis]) !== 1) {
  throw new Error(`invalid phase-encoding vector '${peVector}' (expected one of ±1 on one axis, e.g. "0 -1 0")`);
}
if (!(readout > 0)) throw new Error(`invalid readout time '${readoutText}'`);
if (!(Number.isInteger(threads) && threads > 0)) throw new Error(`invalid thread count '${threadsText}'`);

const b0Bytes = new Uint8Array(await readFile(b0Path));
const [[a, b, c], [d, e, f], [g, h, k]] = (await readImage(b0Bytes)).affine;
const determinant = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g);
const sign = axis === 0 && determinant > 0 ? -vector[axis] : vector[axis];
const pe = `${'ijk'[axis]}${sign < 0 ? '-' : ''}`;

const started = Date.now();
console.log(`Synb0-DisCo: phase encoding ${vector.join(' ')} (FSL axes) = ${pe} (voxel axes), readout ${readout} s, ${threads} threads`);
const clock = () => `[${((Date.now() - started) / 1000).toFixed(1).padStart(6)} s]`;
let last = '';
// One line per stage, per fold and per field level.
const onProgress = ({ stage, done, total, line }) => {
  let text = stage;
  if (stage === 'network' && total) text = `network, fold ${done + 1} of ${total}`;
  else if (line) text = `field, ${line.replace(/:.*$/, '')}`;
  else if (stage === 'unwarp') return;
  else if (stage === 'n4') text = 'n4 skipped (the T1 is already N4-corrected)';
  if (text !== last) console.log(`${clock()} Synb0-DisCo: ${(last = text)}`);
};

const assets = await readAssets({ directory: resolve(root, 'models'), offline: true });
const runtime = await nodeRuntime({ threads });
// The port's MindGrab starts one thread per core it sees: give it <threads>.
const { loadMindgrabCpu } = await import(new URL('node_modules/@neurodesk/node-drivers/src/mindgrab.js', sdc).href);
let mindgrab = null;
runtime.mindgrab = async (image, { signal } = {}) => {
  mindgrab ??= await loadMindgrabCpu(new URL('node_modules/@brainchop/core/package.json', sdc).href);
  const out = await mindgrab.segment(image, { model: 'mindgrab', mask: true, gzipOutput: true, threads, signal });
  if (!out?.mask) throw new Error('MindGrab returned no brain mask.');
  return new Uint8Array(out.mask);
};
const result = await correctSynb0({
  dwi: b0Bytes,
  bval: '0\n',
  bvec: '0\n0\n0\n',
  sidecar: null,
  fileName: 'b0.nii.gz',
  t1w: new Uint8Array(await readFile(t1Path)),
  phaseEncodingDirection: pe,
  totalReadoutTime: readout,
  assets,
  // The T1 is already N4-corrected (anat_prepare_t1.sh): skip the port's N4.
  runtime: { ...runtime, n4T1: async (image) => image },
  onProgress,
});

await mkdir(outDir, { recursive: true });
const write = (name, bytes) => writeFile(join(outDir, name), bytes);
await write('field_hz.nii.gz', result.files[result.names.field]);
await write('synb0_b0.nii.gz', result.files[result.names.synthetic]);
await write('b0_corrected.nii.gz', result.files[result.names.image]);
await write('t1_mask_mindgrab.nii.gz', gzipSync(result.intermediate.t1wMask, { level: 6 }));
const report = {
  phase_encoding: { acqparams: vector.join(' '), voxel_axes: pe },
  registration_dice: Number(result.qc.registrationDice.toFixed(4)),
  warning: result.qc.warning,
  white_matter_peak: Number(result.qc.whiteMatterPeak.toFixed(2)),
  seconds: Math.round((Date.now() - started) / 100) / 10,
  threads,
  provenance: result.provenance,
};
await write('synb0.json', `${JSON.stringify(report, null, 2)}\n`);
console.log(`${clock()} Synb0-DisCo: done; T1 to template brain Dice ${report.registration_dice}`);
if (report.warning) console.log(`WARNING: ${report.warning}`);
