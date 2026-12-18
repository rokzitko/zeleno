import { before, test } from 'node:test'
import assert from 'node:assert/strict'
import { initialize, compute, pick } from '../src/engine'
import { initial, preset } from '../src/presets'
import { latticeNames, part, pole, type Model } from '../src/model'
import { extendTau, limits, panDomain, sampling, scaleDomain, widerDomain } from '../src/zoom'
import {
  fromHash,
  hasPrivateData,
  link,
  readMeasure,
  readSession,
  rows,
  sampled,
  toParts,
  writeMeasure,
} from '../src/exchange'

before(initialize)
const run = (m: Model) => compute(m, 'G', false, false)
function close(x: number, y: number, eps = 1e-10) {
  assert.ok(Math.abs(x - y) <= eps, `Expected ${x} within ${eps} of ${y}`)
}

test('Hubbard atom: exact poles, one zero, moments, times and Matsubara values', () => {
  const m = preset(),
    v = compute(m)
  assert.deepEqual(v.poles, [
    [-1, 0.5],
    [1, 0.5],
  ])
  assert.deepEqual(v.moments, [1, 0, 1])
  close(v.zeros[0], 0)
  for (const [w, r, i] of v.fields.iw) {
    close(r, 0)
    close(i, -w / (w * w + 1))
  }
  for (const [t, g] of v.fields.tau) close(g, -Math.cosh(t - 4) / (2 * Math.cosh(4)))
  for (const [t, r, i] of v.fields.time) {
    close(r, 0)
    close(i, -Math.cos(t))
  }
  const wide = run({ ...m, eta: 0.8 })
  assert.deepEqual(wide.fields.iw, v.fields.iw)
  assert.deepEqual(wide.fields.tau, v.fields.tau)
  close(wide.occupation, 0.5)
  for (const beta of [0.101, 0.112, 421.36]) {
    const hot = run({ ...m, beta })
    assert.equal(hot.fields.tau.at(-1)![0], beta)
    close(hot.occupation, 0.5)
  }
})
test('Continuum, pole weights, thermal occupation, and negative weight', () => {
  const m = preset('mixed')
  const v = run({ ...m, beta: 200 })
  close(v.moments[0], 1)
  close(v.moments[1], 0.3)
  close(v.occupation, 0.45)
  assert.throws(() => run({ ...m, raw: [pole(0, -1)] }), /unrestricted/)
  assert.ok(run({ ...m, raw: [pole(0, -1)], unrestricted: true }).bad)
  assert.equal(
    pick([
      [1, 0, -0.5],
      [3, 0, -0.1],
    ]).status,
    1,
  )
})
test('Zero broadening is the retarded boundary, with discrete weights outside the curve', () => {
  const atom = compute({ ...preset(), eta: 0 }, 'G', true, false)
  assert.equal(atom.bad, false)
  assert.equal(atom.fields.real.filter(([, r]) => !Number.isFinite(r)).length, 2)
  for (const [x, r, i] of atom.fields.real) {
    if (Math.abs(x) === 1) continue
    close(r, x / (x * x - 1))
    close(i, 0)
  }
  for (const [, rho] of atom.fields.density) close(rho, 0)
  close(atom.fields.time[0][2], -1)
  close(atom.fields.cumulative.at(-1)![1], 1)
  const flat = run({ ...preset(), raw: [part('Flat band')], eta: 0 })
  assert.equal(flat.bad, false)
  for (const [x, r, i] of flat.fields.real) {
    if (Math.abs(x) === 1) continue
    close(r, Math.log(Math.abs((x + 1) / (x - 1))) / 2)
    close(i, Math.abs(x) < 1 ? -Math.PI / 2 : 0)
  }
  const session = { ...initial(), model: { ...preset(), eta: 0 } }
  assert.deepEqual(fromHash(new URL(link(session, 'https://example.org')).hash), session)
  assert.throws(() => readSession(JSON.stringify({ ...session, model: { ...session.model, eta: -1 } })))
  assert.ok(run({ ...preset(), eta: 0, unrestricted: true, raw: [pole(0, -1)] }).bad)
})
test('Retarded limit handles Dyson zeros, lattice singularities and finite-window transforms', () => {
  const dimer = run({ ...preset('share'), eta: 0 })
  assert.ok(!dimer.bad && !dimer.badInput)
  const unrestricted = compute({ ...preset('share'), eta: 0, unrestricted: true }, 'G', true, false)
  assert.deepEqual(unrestricted.poles, dimer.poles)
  assert.deepEqual(unrestricted.fields.real, dimer.fields.real)
  close(unrestricted.fields.time[0][2], -1)
  assert.deepEqual(
    dimer.fields.real.find(([x]) => !x),
    [0, 0, 0],
  )
  const finite = run({ ...preset('finite'), eta: 0 })
  close(finite.fields.real.find(([x]) => !x)![2], -0.4)
  assert.ok(!finite.bad && !finite.badInput)
  for (const name of ['square', 'fkMetal', 'fkInsulator', 'fkCritical'] as const) {
    const v = compute({ ...preset(name), eta: 0 }, 'G', true, false)
    assert.ok(!v.bad && !v.badInput, name)
    close(v.fields.time[0][2], -1, 0.002)
    close(v.fields.cumulative.at(-1)![1], 1, 0.002)
    const center = v.fields.real.find(([x]) => !x)!
    if (name === 'square') {
      assert.ok(!Number.isFinite(center[1]))
      close(v.fields.delta.find(([x]) => !x)![2], 0)
      const mid = v.fields.real.find(([x]) => Math.abs(x - 0.75) < 1e-12)!
      assert.ok(mid.every(Number.isFinite))
    } else close(center[2], name === 'fkMetal' ? -1.6 : 0, 1e-5)
  }
})
test('Nonanalytic edges and log peaks survive a native round trip', () => {
  for (const id of ['soft', 'saddle'] as const) {
    const m = preset(id),
      v = compute(m, 'G', true, false)
    const s = readMeasure(v.text.raw!)
    const t = readMeasure(writeMeasure(s, 'eV'))
    assert.deepEqual(t, s)
    const restored = run({ ...m, raw: toParts(t) })
    close(restored.moments[0], 1)
    close(restored.moments[2], id === 'soft' ? 3 / 7 : 1 / 9)
    const [h, , weight] = v.fields.resolution[0]
    close(weight, id === 'soft' ? h ** 1.5 : h * (1 - Math.log(h)))
  }
})
test('Gap pole, finite bath and equivalent self-energy', () => {
  const gap = run(preset('gap')),
    finite = run(preset('finite'))
  close(gap.poles[1][1], 2 / 3)
  close(finite.poles[0][1], 3 / 8)
  const dimer = run({ ...preset('share'), delta: [pole(0, 1)], sigma: [] })
  const split = run(preset('share'))
  dimer.fields.iw.forEach(([, r, i], k) => {
    close(r, split.fields.iw[k][1], 1e-14)
    close(i, split.fields.iw[k][2], 1e-14)
  })
})
test('Lattice moments and Bethe self-consistency', () => {
  for (const lattice of latticeNames) {
    const m = { ...preset('square'), lattice }
    const v = run(m)
    const variance = {
      Chain: 0.5,
      Square: 0.25,
      Cubic: 1 / 6,
      Hypercubic: 1,
      Triangular: 6 / 4.5 ** 2,
      Bethe: 0.25,
      Custom: 1 / 3,
    }[lattice]
    close(v.variance!, variance, 0.0003)
    assert.ok(!v.bad, lattice)
    if (lattice === 'Bethe') {
      const [w, , i] = v.fields.iw[0]
      close(i, 2 * (w - Math.sqrt(w * w + 1)))
      v.fields.real.forEach(([, r, i], k) => {
        close(v.fields.delta[k][1], r / 4)
        close(v.fields.delta[k][2], i / 4)
      })
    }
  }
})
test('FK iterations match the physical cubic root on both sides of the transition', () => {
  for (const id of ['fkMetal', 'fkCritical', 'fkInsulator'] as const) {
    const m = preset(id)
    const solution = run(m)
    const live = run({ ...m, seed: 'metal', iterations: 90 })
    assert.ok(live.residual < 1e-8)
    const [w, , im] = live.fields.iw[0]
    const x = w - im / 4
    close(x ** 3 - w * x ** 2 - (0.25 - m.u ** 2 / 4) * x - (w * m.u ** 2) / 4, 0)
    close(im, solution.fields.iw[0][2], 2e-6)
  }
})
test('IPT inputs retain the Hubbard moment and frozen baths preserve G', () => {
  for (const id of ['metal', 'insulator'] as const) {
    const m = preset(id),
      v = run(m)
    close(v.massS, (m.u * m.u) / 4, 0.00005)
    assert.ok(id === 'metal' ? v.fields.real[250][2] < -1 : v.fields.real[250][2] > -0.02)
    const f = run({
      ...m,
      mode: 'impurity',
      level: v.latticeMean!,
      frozen: { input: m, delta: true, sigma: false },
    })
    f.fields.real.forEach(([, r, i], j) => {
      close(r, v.fields.real[j][1])
      close(i, v.fields.real[j][2])
    })
  }
})
test('Experiment URLs preserve snapshots, signed bands, zoom and analysis', () => {
  const s = initial()
  s.snapshots.push(preset('insulator'))
  s.model.raw.push(part('BCS'), part('Custom'))
  s.zoom.iw = [1, 4]
  s.zoomY = { iw: [-0.5, 0.125], plane: [-1, 3] }
  s.zoomAxes = { iw: 'y', plane: 'xy' }
  s.view = 'Analysis'
  const url = link(s, 'https://example.org/nano/#old')
  assert.deepEqual(fromHash(new URL(url).hash), s)
  assert.throws(() => readSession('{"version":123}'))
  assert.throws(() => fromHash('#experiment=invalid'))
})
test('Sample export includes both conjugate partners; tables reject nonfinite rows', () => {
  assert.match(sampled([[1, 0.5, -0.5]], 'iw', Math.PI), /\n-1 0.5 0.5\n1 0.5 -0.5\n/)
  assert.deepEqual(rows('x, y\n-1,.25\n1,.75'), [
    [-1, 0.25],
    [1, 0.75],
  ])
  assert.throws(() => rows('1,2\n2,NaN'))
})
test('A mirrored pair shares its specified total residue and the phase map follows zoom', () => {
  const m = { ...preset(), raw: [{ ...pole(1, 0.8), mirror: true }] }
  const v = compute(m, 'G', true, true, 100, { domain: [0.5, 1.5] })
  close(v.moments[0], 0.8)
  close(v.poles[0][1], 0.4)
  close(v.fields.cumulative.at(-1)![1], 0.8)
  const { values, width, height, imagDomain } = v.plane!
  assert.deepEqual(imagDomain, [-0.64 * m.range, 0.64 * m.range])
  const x = 0.5 + 0.5 / width,
    y = imagDomain[1] * (1 - 1 / height)
  const a = 0.4 / ((x + 1) ** 2 + y * y),
    b = 0.4 / ((x - 1) ** 2 + y * y)
  close(values[0], a * (x + 1) + b * (x - 1), 1e-6)
  close(values[1], -y * (a + b), 1e-6)
  close(values[1], -values[(height - 1) * width * 2 + 1])
})
test('Asymmetric phase plots sample both half-planes at their own coordinates', () => {
  const m = { ...preset(), raw: [pole(0, 1)] }
  const { plane } = compute(m, 'G', false, true, 100, { domain: [-8, 2], imagDomain: [-3, 1] })
  const { values, width, height } = plane!
  for (const j of [0, 11, height - 1]) {
    const x = -8 + 5 / width
    const y = 1 - ((j + 0.5) * 4) / height
    const i = j * width * 2
    close(values[i], x / (x * x + y * y), 1e-7)
    close(values[i + 1], -y / (x * x + y * y), 1e-7)
  }
})
test('Axis scaling keeps an arbitrary anchor fixed and respects bounds', () => {
  const scaled = scaleDomain([-2, 6], 0.5, 4)!
  assert.deepEqual(scaled, [1, 5])
  assert.deepEqual(scaleDomain(scaled, 2, 4), [-2, 6])
  assert.deepEqual(scaleDomain([-4, 2], 1.5, 0), [-6, 3])
  assert.deepEqual(scaleDomain([0, 4], 2, 2, [0, 10]), [0, 8])
  assert.deepEqual(scaleDomain([7, 10], 2, 8, [0, 10]), [4, 10])
  assert.deepEqual(scaleDomain([1, 7], 2, 3, [0, 10]), [0, 10])
  assert.equal(scaleDomain([0, 10], 2, 3, [0, 10]), undefined)
  assert.equal(scaleDomain([0, 1], 0, 0.5), undefined)
})
test('Panning preserves span at the time and frequency limits', () => {
  const m = preset()
  assert.deepEqual(panDomain([-1, 3], -2), [-3, 1])
  assert.deepEqual(panDomain([1, 5], -10, limits('time', m)), [0, 4])
  assert.equal(panDomain([0, 4], -2, limits('time', m)), undefined)
  assert.equal(panDomain(limits('tau', m), 10, limits('tau', m)), undefined)
  const cap = limits('iw', m)[1]
  assert.deepEqual(panDomain([2, 6], cap, limits('iw', m)), [cap - 4, cap])
})
test('Wider plots evaluate extra frequencies and times without changing the model grid or transforms', () => {
  const m = preset()
  const baseline = compute(m, 'G', true, false)
  assert.deepEqual(widerDomain([-m.range, m.range]), [-5, 5])
  assert.deepEqual(widerDomain([0, 24 / m.range], limits('time', m)), [0, 48 / m.range])
  const samples = sampling(m, {
    density: [-10, 10],
    time: [0, 48 / m.range],
    iw: [0, 60],
    resolution: [-6, 3],
  })
  const wide = compute(m, 'G', true, false, undefined, { samples })
  assert.deepEqual(wide.fields, baseline.fields)
  assert.deepEqual(wide.moments, baseline.moments)
  const { real, iw, time, resolution, cumulative } = wide.extended
  assert.equal(real![0][0], -10)
  const [x, r, im] = real!.at(-1)!
  close(x, 10)
  const a = 0.5 / ((x + 1) ** 2 + m.eta ** 2),
    b = 0.5 / ((x - 1) ** 2 + m.eta ** 2)
  close(r, (x + 1) * a + (x - 1) * b)
  close(im, -m.eta * (a + b))
  const [w, , g] = iw!.at(-1)!
  assert.ok(w >= 60)
  close(g, -w / (1 + w * w))
  close(time!.at(-1)![2], -Math.cos(48 / m.range))
  close(resolution![0][0], 1e-6)
  close(resolution!.at(-1)![0], 1e3)
  close(cumulative!.at(-1)![1], 1)
  const lattice = { ...preset('square'), lattice: 'Bethe' as const, range: 0.65 }
  const regular = compute(lattice, 'G', true, false)
  const extended = compute(lattice, 'G', true, false, undefined, {
    samples: sampling(lattice, { real: [-2, 2] }),
  })
  assert.deepEqual(extended.fields, regular.fields)
  assert.ok(extended.extended.cumulative!.at(-1)![1] > regular.fields.cumulative.at(-1)![1])
})
test('Imaginary-time zoom preserves fermionic jumps and antiperiodicity', () => {
  assert.deepEqual(
    extendTau(
      [
        [0, -0.75],
        [1, -0.25],
      ],
      [-1, 2],
    ),
    [
      [-1, 0.75],
      [0, 0.25],
      [0, NaN],
      [0, -0.75],
      [1, -0.25],
      [1, NaN],
      [1, 0.75],
      [2, 0.25],
    ],
  )
})
test('Rescaled native DOS retains moments and dense bands do not split into lines at small η', () => {
  for (const lattice of ['Bethe', 'Square', 'Triangular', 'Chain'] as const) {
    const m = { ...preset('square'), lattice, scale: 0.7, equalVariance: true }
    const v = run(m)
    const raw = toParts(readMeasure(v.text.dos!))
    const check = run({ ...preset(), raw })
    close(check.moments[0], 1)
    close(check.moments[2] - check.moments[1] ** 2, 0.49)
    close(check.fields.iw[0][2], v.fields.iw[0][2], 1e-9)
  }
  const v = run({ ...preset('square'), eta: 0.001 })
  const interior = v.fields.density.filter(([x]) => x > 0.3 && x < 0.7)
  assert.ok(interior.every(([, y], i) => i === 0 || y < interior[i - 1][1]))
})
test('A frozen live FK bath reproduces the iterate, including its initial-guess moment', () => {
  const input = { ...preset('fkCritical'), iterations: 2, seed: 'metal' as const }
  const m: Model = {
    ...input,
    mode: 'impurity',
    sigma: [],
    iterations: 0,
    frozen: { input, delta: true, sigma: true },
  }
  const f = run(m),
    v = run(input)
  close(v.massS, 0.25 * (1 - (1 - input.mixing) ** 2))
  close(f.moments[2], v.moments[2])
  f.fields.iw.forEach(([, r, i], j) => {
    close(r, v.fields.iw[j][1])
    close(i, v.fields.iw[j][2])
  })
  const s = { ...initial(), model: m }
  assert.deepEqual(fromHash(new URL(link(s, 'https://example.org/')).hash), s)
  input.imported = true
  assert.ok(hasPrivateData(s))
  assert.throws(() => readSession(JSON.stringify({ ...s, model: { ...input, lattice: 'Chain' } })))
})
test('A signed bath fails an independent Pick check even if Σ compensates it', () => {
  const v = run({ ...preset('share'), sigma: [pole(0, 2)], delta: [pole(0, -1)], unrestricted: true })
  assert.equal(v.checks.delta?.status, 1)
  assert.ok(v.badInput)
  assert.equal(v.bad, false)
})
