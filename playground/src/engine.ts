import init, { type Core } from '../wasm/engine.mjs'
import { type Model, type Part, type Pair, type Plane, type Triple, grid } from './model'
import { lattice, shape, type Measure } from './presets'
import { readMeasure, writeMeasure } from './exchange'
import { sampling } from './zoom'

let lib: Core
let serial = 0
const pi = Math.PI
export async function initialize() {
  lib = await init()
}
function withString(text: string, fn: (p: number) => number) {
  const p = lib.stringToNewUTF8(text)
  try {
    return fn(p)
  } finally {
    lib._free(p)
  }
}
function check(ok: number) {
  if (!ok) throw new Error(lib.UTF8ToString(lib._error_text()) || 'Spectral integration failed.')
}
export function pick(values: Triple[]) {
  const rows = values.filter(([w]) => w > 0).slice(0, 12)
  const min = withString(rows.map((r) => r.join(' ')).join('\n'), (p) => lib._pick(p))
  return { min, status: Number.isFinite(min) ? lib._imaginary() : 2 }
}
type Eval = (x: number, y: number) => Pair
export function inv([a, b]: Pair): Pair {
  const d = a * a + b * b
  return [a / d, -b / d]
}
function shift([x, y]: Pair, d: number): Pair {
  return [x + d, y]
}
function sub([x, y]: Pair, [u, v]: Pair): Pair {
  return [x - u, y - v]
}
function add([x, y]: Pair, [u, v]: Pair): Pair {
  return [x + u, y + v]
}
function times([x, y]: Pair, s: number): Pair {
  return [x * s, y * s]
}
const zero: Pair = [0, 0]
const singular: Pair = [NaN, NaN]
const finite = ([x, y]: Pair) => Number.isFinite(x) && Number.isFinite(y)

class Spectrum {
  id = ++serial
  constructor(s?: Measure) {
    if (s) check(withString(writeMeasure(s), (p) => lib._put(this.id, p)))
  }
  text() {
    const p = lib._dump(this.id)
    check(p)
    return lib.UTF8ToString(p)
  }
  measure() {
    return readMeasure(this.text())
  }
  scale(c: number) {
    if (!Number.isFinite(c)) throw new Error('Cannot normalize a zero or nonfinite spectral weight.')
    check(lib._scale(this.id, c))
  }
  scalar(op: number, x = 0, y = 0) {
    const result = lib._sample(this.id, op, x, y)
    if (!Number.isFinite(result)) check(0)
    return result
  }
  moment(k = 0) {
    return this.scalar(2, k)
  }
  mass(a: number, b: number) {
    return this.scalar(5, a, b)
  }
  complex(x: number, y: number, op = 0): Pair {
    const value: Pair = [lib._sample(this.id, op, x, y), lib._imaginary()]
    // At a true divergence the plot breaks the curve. Other native failures
    // must reach the user, not be interpreted as poles by Dyson's equation.
    if (
      op === 0 &&
      y === 0 &&
      !finite(value) &&
      !/divergen|singularity|discrete pole/i.test(lib.UTF8ToString(lib._error_text()))
    )
      check(0)
    return value
  }
  density(x: number) {
    return lib._sample(this.id, 1, x, 0)
  }
}

function assemble(cs: Part[], m: Model) {
  const measure: Measure = { poles: [], bands: [] }
  const stats: { name: string; mass: number; first: number; occupied: number; index: number }[] = []
  cs.forEach((c, i) => {
    if (c.off) return
    const s = shape(c)
    if (!m.unrestricted && (c.w < 0 || s.bands.some((b) => b.xy.some((row) => row[1] < 0))))
      throw new Error(
        'Signed weights require unrestricted editing. Check the component or enable it under Parameters.',
      )
    const input = new Spectrum(s)
    const factor = c.kind === 'Custom' ? c.w : c.w / input.moment()
    input.scale(factor)
    for (const b of s.bands) for (const row of b.xy) row[1] *= factor
    for (const row of s.poles) row[1] *= factor
    measure.bands.push(...s.bands)
    measure.poles.push(...s.poles)
    stats.push({
      name: c.name || c.kind,
      index: i,
      mass: input.moment(),
      first: input.moment(1),
      occupied: input.scalar(3, m.beta),
    })
  })
  return { s: new Spectrum(measure), stats, measure }
}

// Integrate each cosine-spaced cell with Zeleno. The raster uses its
// midpoint. For line plots integrate a constant density across the cell,
// so that taking η below the cell width does not create fictitious poles.
function preview(s: Measure, n: number, boundary?: Spectrum): Eval {
  const ws: number[] = [],
    xs: number[] = [],
    hs: number[] = []
  const push = (x: number, w: number, h = 0) => {
    if (w || (boundary && h)) {
      xs.push(x)
      ws.push(w)
      hs.push(h)
    }
  }
  for (const [x, w] of s.poles) push(x, w)
  const discrete = xs.length
  const cells: { t: Spectrum; a: number; z: number; start: number; end: number }[] = []
  for (const b of s.bands) {
    const t = new Spectrum({ bands: [b], poles: [] })
    const [a, z] = b.window ?? [b.xy[0][0], b.xy.at(-1)![0]]
    const start = xs.length
    const edges = grid(0, pi, n + 1).map((t) => a + ((z - a) * (1 - Math.cos(t))) / 2)
    edges[n] = z
    for (let i = 0; i < n; i++) {
      const h = edges[i + 1] - edges[i]
      if (h > 0) push((edges[i] + edges[i + 1]) / 2, t.mass(edges[i], edges[i + 1]), h)
    }
    cells.push({ t, a, z, start, end: xs.length })
  }
  return (x, y) => {
    let re = 0,
      im = 0
    const count = boundary ? discrete : xs.length
    for (let i = 0; i < count; i++) {
      const d = x - xs[i],
        r = ws[i] / (d * d + y * y)
      re += d * r
      im -= y * r
    }
    if (boundary && y === 0) {
      // Principal value: subtract ρ(x) on each band, integrating the constant
      // analytically. This avoids artificial logarithms at internal cell edges.
      // Use the native transform at physical edges, including shared boundaries.
      for (const { t, a, z, start, end } of cells) {
        if (Math.min(Math.abs(x - a), Math.abs(x - z)) < (z - a) * 0.005) return boundary.complex(x, 0)
        const rho = t.density(x)
        if (rho) re += rho * Math.log(Math.abs((x - a) / (x - z)))
        im -= pi * rho
        for (let i = start; i < end; i++) {
          const d = x - xs[i],
            h = hs[i]
          // Close to x use a divided difference of point densities; an
          // averaged cell density in the numerator would leave a spurious pole.
          if (Math.abs(d) < h * 1e-4) re += 2 * (t.density(xs[i] - h / 4) - t.density(xs[i] + h / 4))
          else if (Math.abs(d) < 2 * h) re += ((t.density(xs[i]) - rho) * h) / d
          else re += (ws[i] - rho * h) / d
        }
      }
      return [re, im]
    }
    for (let i = count; i < xs.length; i++) {
      const d = x - xs[i],
        h = hs[i],
        rho = ws[i] / h
      const ratio = (2 * d * h) / ((d - h / 2) ** 2 + y * y)
      re +=
        rho *
        0.5 *
        (ratio > -0.99
          ? Math.log1p(ratio)
          : Math.log(((d + h / 2) ** 2 + y * y) / ((d - h / 2) ** 2 + y * y)))
      im -= rho * Math.atan2(y * h, d * d + y * y - (h * h) / 4)
    }
    return [re, im]
  }
}
function functions(s: Spectrum, measure: Measure) {
  const many = measure.bands.reduce((a, b) => a + (b.p || b.q || b.l || b.r ? b.xy.length : 0), 0) > 48
  const signed =
    measure.poles.some(([, w]) => w < 0) || measure.bands.some((b) => b.xy.some(([, y]) => y < 0))
  const fast = preview(measure, 256)
  const direct: Eval = (x, y) => s.complex(x, y)
  return { fast, full: many ? preview(measure, 1536, s) : direct, many, signed }
}
// The square root is asymptotic to z on both sides of the cut.
export function bethe([x, y]: Pair, d: number, chain = false): Pair {
  const r = x * x - y * y - d * d,
    h = Math.hypot(r, 2 * x * y)
  // Recover the smaller component from a*b=x*y without cancellation.
  const large = Math.sqrt((h + Math.abs(r)) / 2)
  const small = large ? Math.abs(x * y) / large : 0
  const a = (x < 0 ? -1 : 1) * (r >= 0 ? large : small)
  const b = (y < 0 ? -1 : 1) * (r >= 0 ? small : large)
  return chain ? inv([a, b]) : times(inv([x + a, y + b]), 2)
}

function bathLattice(m: Model) {
  const { s } = assemble(lattice(m), m)
  if (!(s.moment() > 0)) throw new Error('The lattice DOS needs positive mass.')
  const mass = s.moment()
  s.scale(1 / mass)
  let variance = s.moment(2) - s.moment(1) ** 2
  const scale = m.equalVariance ? m.scale / Math.sqrt(variance) : 1
  if (!Number.isFinite(scale)) throw new Error('A single lattice level has zero variance.')
  variance *= scale * scale
  const d = m.scale * scale
  const mean = s.moment(1) * scale
  const analytic = m.lattice === 'Bethe' || m.lattice === 'Chain'
  const f = analytic ? null : functions(s, s.measure())
  const transform = (q: Pair, fast: boolean) =>
    analytic
      ? bethe(q, d, m.lattice === 'Chain')
      : times((fast ? f!.fast : f!.full)(q[0] / scale, q[1] / scale), 1 / scale)
  const dos = s.measure()
  if (scale !== 1) {
    for (const pole of dos.poles) pole[0] *= scale
    for (const band of dos.bands) {
      band.window = band.window?.map((x) => scale * x)
      band.xy = band.xy.map(([x, y]) => [scale * x, y / scale ** (1 + band.p + band.q)])
    }
  }
  return {
    variance,
    mean,
    d,
    mass,
    transform,
    weight: (a: number, b: number) => s.mass(a / scale, b / scale),
    density: (x: number) => s.density(x / scale) / scale,
    text: writeMeasure(dos),
    poles: dos.poles,
    approx: f?.many,
  }
}

interface Point {
  g: Pair
  sigma: Pair
  delta: Pair
  weiss: Pair
  residual: number
}
type Evaluate = (x: number, y: number, fast?: boolean) => Point
function evaluator(
  m: Model,
  sigma: ReturnType<typeof functions>,
  delta: ReturnType<typeof functions>,
  lat?: ReturnType<typeof bathLattice>,
  frozen?: Evaluate,
): Evaluate {
  const fk = m.mode === 'dmft' && m.iterations > 0
  const level = lat ? lat.mean : m.level
  return (x, y, fast = false) => {
    const z: Pair = [x + m.mu, y]
    let s =
      fk && m.seed !== 'current'
        ? m.seed === 'metal' || m.u === 0
          ? zero
          : times(inv(z), m.u ** 2 / 4)
        : shift((fast ? sigma.fast : sigma.full)(x, y), m.hartree)
    const ref = frozen?.(x, y, fast)
    if (ref && m.frozen?.sigma) s = add(s, ref.sigma)
    let residual = 0
    if (lat && fk) {
      for (let i = 0; i < m.iterations; i++) {
        // A pole of the seed survives mixing. At the centered pole the
        // unmixed update also diverges for nonzero U.
        if (y === 0 && !finite(s)) {
          if (m.mixing < 1 || (x === 0 && m.u !== 0)) break
          s = m.u === 0 ? zero : times(inv(z), m.u ** 2 / 4)
          continue
        }
        const g = bethe(sub(z, s), lat.d)
        const target = m.u === 0 ? zero : times(inv(sub(z, times(g, lat.variance))), m.u ** 2 / 4)
        const diff = sub(target, s)
        residual = Math.hypot(...diff)
        s = shift([s[0], s[1] + m.mixing * diff[1]], m.mixing * diff[0])
        if (residual < 1e-12) break
      }
    }
    const bare = shift(z, -level)
    const q = sub(z, s)
    // At a self-energy pole the normalized lattice transform is ~1/q
    // and Δ ~ variance/q. Do not pass an infinite q to a Hilbert transform.
    if (lat && y === 0 && !finite(s)) return { g: zero, sigma: s, delta: zero, weiss: inv(bare), residual }
    const g = lat ? lat.transform(q, fast) : null
    let bath = g
      ? m.lattice === 'Bethe'
        ? times(g, lat!.variance)
        : sub(shift(q, -level), y === 0 && !finite(g) ? zero : inv(g))
      : (fast ? delta.fast : delta.full)(x, y)
    if (ref && m.frozen?.delta) bath = add(bath, ref.delta)
    const w = sub(bare, bath)
    const selfPole = y === 0 && !finite(s),
      bathPole = y === 0 && !finite(bath)
    const ambiguous = selfPole && bathPole && (sigma.signed || delta.signed || m.frozen?.input.unrestricted)
    return {
      g: g ?? (ambiguous ? singular : selfPole || bathPole ? zero : inv(sub(w, s))),
      sigma: s,
      delta: bath,
      weiss: bathPole ? zero : inv(w),
      residual,
    }
  }
}
function frozenInput(m: Model) {
  if (m.mode !== 'impurity' || !m.frozen) return
  const src = m.frozen.input,
    lat = bathLattice(src)
  const seed = assemble(src.sigma, src)
  const sigma = functions(seed.s, seed.measure)
  const fn = evaluator(src, sigma, sigma, lat)
  return { fn, variance: lat.variance, sigmaMass: solverMass(src, seed.s.moment()) }
}
function solverMass(m: Model, initial: number) {
  if (!m.iterations) return initial
  const target = (m.u * m.u) / 4
  const seed = m.seed === 'current' ? initial : m.seed === 'metal' ? 0 : target
  return target + (seed - target) * (1 - m.mixing) ** m.iterations
}

function fourier(iw: Triple[], beta: number, mom: number[], tau: number) {
  const analytic = -mom[0] / 2 + (mom[1] * (tau - beta / 2)) / 2 + (mom[2] * tau * (beta - tau)) / 4
  let sum = 0
  for (const [w, r, i] of iw)
    sum += (r + mom[1] / w ** 2) * Math.cos(w * tau) + (i + mom[0] / w - mom[2] / w ** 3) * Math.sin(w * tau)
  return analytic + (2 * sum) / beta
}
export function timeKernel(e: number, tau: number, beta: number) {
  return -Math.exp(e >= 0 ? -tau * e : (beta - tau) * e) / (1 + Math.exp(-beta * Math.abs(e)))
}

function planeData(fn: Evaluate, which: Plane, domain: Pair, imagDomain: Pair, width: number) {
  const height = Math.round(width * 0.16) * 2
  const values = new Float32Array(width * height * 2)
  const span = domain[1] - domain[0]
  const symmetric = imagDomain[0] === -imagDomain[1]
  for (let j = 0; j < (symmetric ? height / 2 : height); j++) {
    const y = imagDomain[1] - (imagDomain[1] - imagDomain[0]) * ((j + 0.5) / height)
    for (let i = 0; i < width; i++) {
      const z = fn(domain[0] + (span * (i + 0.5)) / width, Math.abs(y), y !== 0)
      const [re, im] = which === 'G' ? z.g : which === '1/G' ? inv(z.g) : which === 'Δ' ? z.delta : z.sigma
      const p = 2 * (j * width + i),
        q = 2 * ((height - j - 1) * width + i)
      values[p] = re
      values[p + 1] = y < 0 ? -im : im
      if (symmetric) {
        values[q] = re
        values[q + 1] = -im
      }
    }
  }
  return { values, width, height, imagDomain, domain }
}
function roots(poles: number[][]) {
  if (poles.length > 200 || poles.some((p) => p[1] < 0)) return []
  const xs = Array.from(new Set(poles.filter((p) => p[1] !== 0).map((p) => p[0]))).sort((a, b) => a - b)
  return xs.slice(1).map((right, i) => {
    let left = xs[i]
    for (let k = 0; k < 52; k++) {
      const mid = (left + right) / 2
      if (poles.reduce((v, [e, w]) => v + (w ? w / (mid - e) : 0), 0) > 0) left = mid
      else right = mid
    }
    return (left + right) / 2
  })
}

export function compute(
  m: Model,
  plane: Plane = 'G',
  detail = true,
  raster = true,
  planeWidth = 480,
  {
    domain,
    imagDomain,
    samples = sampling(m),
  }: { domain?: Pair; imagDomain?: Pair; samples?: ReturnType<typeof sampling> } = {},
) {
  lib._clear_spectra()
  serial = 0
  const raw = m.mode === 'raw',
    dmft = m.mode === 'dmft'
  const a = assemble(raw ? m.raw : [], m),
    s = assemble(raw ? [] : m.sigma, m),
    d = assemble(m.mode === 'impurity' ? m.delta : [], m)
  const lat = dmft ? bathLattice(m) : undefined
  const af = functions(a.s, a.measure),
    sf = functions(s.s, s.measure),
    df = functions(d.s, d.measure)
  const notes: string[] = []
  if (
    m.sigma.some((c) => !c.off && (c.source === 'metal' || c.source === 'insulator')) &&
    !raw &&
    (!m.iterations || m.seed === 'current')
  )
    notes.push(
      'The Hubbard input is a precomputed, zero-temperature Bethe IPT approximation. Changing β only changes thermal sampling. The live solver implements Falicov–Kimball.',
    )
  if (m.source === 'shiba')
    notes.push(
      'The wide-band Shiba model includes only the continuum for 1 ≤ |E| ≤ 4. Its weight is not normalized to one.',
    )
  if (m.lattice === 'Custom' && lat && Math.abs(lat.mass - 1) > 1e-6)
    notes.push(`Lattice DOS divided by its mass (${lat.mass.toPrecision(6)}) in the lattice integral.`)
  if (af.many || sf.many || df.many || lat?.approx)
    notes.push('Dense singular tables: finite-frequency curves use 1,536 integrated cells per band.')
  const frozen = frozenInput(m)
  const fn: Evaluate = raw
    ? (x, y, fast) => ({
        g: (fast ? af.fast : af.full)(x, y),
        sigma: zero,
        delta: zero,
        weiss: zero,
        residual: 0,
      })
    : evaluator(m, sf, df, lat, frozen?.fn)
  let spectral = raw ? a.s : undefined
  if (
    m.mode === 'impurity' &&
    !frozen &&
    !sf.signed &&
    !df.signed &&
    s.measure.poles.length + d.measure.poles.length < 128
  ) {
    const candidate = new Spectrum()
    if (lib._impurity(candidate.id, d.s.id, s.s.id, m.level + m.hartree - m.mu)) spectral = candidate
  }
  const m1 = (lat?.mean ?? m.level) + m.hartree - m.mu
  const massS = solverMass(m, s.s.moment()) + (m.frozen?.sigma && frozen ? frozen.sigmaMass : 0)
  const massD = (lat?.variance ?? d.s.moment()) + (m.frozen?.delta && frozen ? frozen.variance : 0)
  const moments = raw ? [0, 1, 2].map((k) => a.s.moment(k)) : [1, m1, m1 * m1 + massS + massD]
  const { range, beta, eta, probe } = m
  const staticLattice = lat && !m.iterations && !s.measure.bands.length && !s.measure.poles.length
  if (staticLattice && lat.poles.length) {
    // A noninteracting discrete DOS transfers its poles directly to G.
    const shifted = readMeasure(lat.text)
    const offset = m.hartree - m.mu
    for (const pole of shifted.poles) pole[0] += offset
    for (const band of shifted.bands) {
      band.window = band.window?.map((e) => e + offset)
      for (const row of band.xy) row[0] += offset
    }
    spectral = new Spectrum(shifted)
  }
  const represented = spectral?.measure()
  const poles = represented?.poles ?? []
  const zeros = represented?.bands.length === 0 ? roots(poles) : []
  // Resolve narrow Lorentzians even if the global display window is wide.
  const markers = {
    density: poles,
    sigma: m.iterations ? [] : s.measure.poles,
    delta: d.measure.poles,
    dos: lat?.poles ?? [],
  }
  const energies = Array.from(
    new Set(
      Object.values(markers)
        .flat()
        .map(([e]) => e),
    ),
  )
  const outer = samples.energy
  const fine =
    energies.length < 64 && eta > 0 && eta < outer / 60
      ? energies
          .flatMap((e) => grid(-6, 6, 49).map((t) => e + eta * t))
          .filter((x) => eta < range / 60 || Math.abs(x) > range)
      : []
  const base = grid(-range, range, 501)
  // Keep the original mesh intact. Sample the newly exposed wings separately,
  // so a wider axis never coarsens the central spectrum.
  if (outer > range) {
    const wing = grid(range, outer, 251).slice(1)
    base.push(...wing)
    base.unshift(...wing.map((x) => -x).reverse())
  }
  // Snap roundoff-level coincidences to the exact pole, avoiding samples
  // one ulp to one side with a misleadingly huge real part.
  if (eta === 0)
    for (const e of energies) {
      const offset =
        Math.abs(e) <= range
          ? Math.abs(e) / range
          : outer > range
            ? 1 + (Math.abs(e) - range) / (outer - range)
            : Infinity
      const i = (base.length - 1) / 2 + Math.sign(e) * Math.round(offset * 250)
      if (Math.abs(base[i] - e) <= 8 * Number.EPSILON * Math.max(range, Math.abs(e))) base[i] = e
    }
  const xs = Array.from(
    new Set([...base, ...[...energies, ...fine].filter((x) => Math.abs(x) < outer)]),
  ).sort((a, b) => a - b)
  const poleEnergies = new Set(poles.filter(([, w]) => w !== 0).map(([e]) => e))
  const points = xs.map((x) => {
    const p = fn(x, eta)
    if (eta === 0 && poleEnergies.has(x)) p.g = singular
    return p
  })
  const trace = (key: 'g' | 'sigma' | 'delta' | 'weiss'): Triple[] => points.map((p, i) => [xs[i], ...p[key]])
  const real = trace('g'),
    sigma = trace('sigma'),
    delta = trace('delta'),
    weiss = trace('weiss')
  const density: Triple[] = real.map(([x, , im]) => {
    const continuum = spectral?.density(x) ?? NaN
    return [x, eta === 0 && poleEnergies.has(x) ? continuum : -im / pi, continuum]
  })
  if (eta === 0)
    notes.push(
      'η → 0⁺: curves show retarded boundary values. Stems carry discrete weights. Singular samples are omitted from curves, damping checks and sampled exports.',
    )
  const dos: Triple[] = xs.map((x) => [x, lat?.density(x) ?? 0, 0])
  const first = xs.findIndex((x) => x >= -range),
    last = xs.findLastIndex((x) => x <= range)
  let residual = 0
  const frequency = (n: number): Triple => {
    const w = (pi * (2 * n + 1)) / beta
    const v = fn(0, w)
    if (n < m.count) residual = Math.max(residual, v.residual)
    return [w, ...v.g]
  }
  const alliw: Triple[] = Array.from(
    { length: spectral ? m.count : Math.max(m.count, Math.min(1536, Math.ceil(128 + 4 * beta))) },
    (_, n) => frequency(n),
  )
  const iw = alliw.slice(0, m.count)
  const displayIw = Array.from({ length: samples.count }, (_, n) => alliw[n] ?? frequency(n))
  const tau: Triple[] = grid(0, beta, 101).map((t) => [
    t,
    spectral ? spectral.scalar(4, t, beta) : fourier(alliw, beta, moments, t),
    0,
  ])
  const occupation = -tau.at(-1)![1]
  if (!spectral) {
    notes.push(
      `G(τ) uses ${alliw.length} positive frequencies with three analytic tail terms. Gᴿ(t) integrates the model’s energy window; cumulative weight starts at the lower edge of the sampled window. ${eta ? 'Both use broadened values.' : 'At zero width, quadrature can miss unresolved poles and narrow features.'}`,
    )
    const half = alliw.slice(0, Math.floor(alliw.length / 2))
    const change = Math.max(...tau.map(([t, g]) => Math.abs(g - fourier(half, beta, moments, t))))
    if (change > 1e-4)
      notes.push(
        `Halving the Matsubara cutoff changes G(τ) by up to ${change.toPrecision(3)}. Check the high-frequency tail before using thermal results.`,
      )
  }
  if (m.mode === 'impurity' && spectral && represented?.bands.length)
    notes.push(
      'Impurity thermal and time integrals use an adaptive reconstruction with separate bound states. Check mesh convergence before quantitative use.',
    )
  const time: Triple[] = [],
    cumulative: Triple[] = [],
    resolution: Triple[] = [],
    tail: Triple[] = []
  const fields = { density, real, iw, tau, time, cumulative, resolution, tail, sigma, delta, weiss, dos }
  const extended: Partial<typeof fields> = {}
  if (outer > range) {
    for (const key of ['density', 'real', 'sigma', 'delta', 'weiss', 'dos'] as const) {
      extended[key] = fields[key]
      fields[key] = fields[key].slice(first, last + 1)
    }
    extended.cumulative = []
  }
  if (samples.count > m.count) extended.iw = displayIw
  if (detail) {
    // In the boundary limit an isolated divergent sample (e.g. the square
    // lattice saddle) must not contaminate the whole time transform.
    const window: Pair[] = []
    let area = 0,
      fullArea = 0
    for (const [i, [x, b]] of density.entries()) {
      // Zoom is a display operation. The time transform still integrates
      // precisely the window selected by the model's energy-range control.
      const inWindow = i > first && i <= last
      if (i && !spectral) {
        const [prev, a] = density[i - 1],
          h = x - prev
        if (eta === 0) {
          const mid = (x + prev) / 2
          const offset = m.mu - m.hartree
          const mass = staticLattice ? lat.weight(prev + offset, x + offset) : (-h * fn(mid, 0).g[1]) / pi
          if (Number.isFinite(mass)) {
            fullArea += mass
            if (inWindow) {
              window.push([mid, mass])
              area += mass
            }
          } else if (!notes.includes('A singular integration cell was skipped.'))
            notes.push('A singular integration cell was skipped.')
        } else {
          const mass = (h * (a + b)) / 2
          fullArea += mass
          if (inWindow) {
            window.push([prev, (h * a) / 2], [x, (h * b) / 2])
            area += mass
          }
        }
      }
      const at = spectral?.mass(-Infinity, x)
      const jump = poles.filter(([e]) => e === x).reduce((a, p) => a + p[1], 0)
      if (i >= first && i <= last) {
        cumulative.push([x, at ?? area, 0])
        if (jump) cumulative.push([x, (at ?? area) + jump, 0])
      }
      if (extended.cumulative) {
        extended.cumulative.push([x, at ?? fullArea, 0])
        if (jump) extended.cumulative.push([x, (at ?? fullArea) + jump, 0])
      }
    }
    const atTime = (t: number): Triple => {
      if (spectral) return [t, ...spectral.complex(t, 0, 6)]
      let re = 0,
        im = 0
      for (const [x, mass] of window) {
        re -= mass * Math.sin(x * t)
        im -= mass * Math.cos(x * t)
      }
      return [t, re, im]
    }
    const end = 24 / range
    time.push(...grid(0, end, 161).map(atTime))
    if (samples.time > end) {
      const steps = Math.ceil(160 * (samples.time / end - 1))
      extended.time = [
        ...time,
        ...grid(end, samples.time, steps + 1)
          .slice(1)
          .map(atTime),
      ]
    }
    const atWidth = (h: number): Triple => [
      h,
      -fn(probe, h).g[1] / pi,
      spectral ? spectral.mass(probe - h, probe + h) : NaN,
    ]
    resolution.push(...grid(-3, 0, 49).map((p) => atWidth(10 ** p * range)))
    const logR = Math.log10(range)
    if (samples.logMin < logR - 3 || samples.logMax > logR) {
      const steps = Math.ceil(16 * (samples.logMax - samples.logMin))
      extended.resolution = grid(samples.logMin, samples.logMax, steps + 1).map((p) => atWidth(10 ** p))
    }
    for (const [w, r, i] of displayIw) {
      let v: Pair = [r, i]
      for (let j = 0; j <= m.order; j++) {
        v = [-w * v[1], w * v[0]]
        if (j < m.order) v[0] -= moments[j]
      }
      tail.push([w, ...v])
    }
    if (extended.iw) {
      extended.tail = tail
      fields.tail = tail.slice(0, m.count)
    }
  }
  const inputs = raw ? [] : iw.slice(0, 12).map(([w]) => ({ w, ...fn(0, w) }))
  const checks = {
    g: pick(iw),
    sigma: raw ? undefined : pick(inputs.map(({ w, sigma }) => [w, ...sigma])),
    delta: raw ? undefined : pick(inputs.map(({ w, delta }) => [w, ...delta])),
    imported: m.data?.chart === 'iw' ? pick(m.data.rows) : undefined,
  }
  const badTrace = (rows: Triple[]) =>
    !rows.some(([, r, i]) => Number.isFinite(r + i)) ||
    rows.some(([, r, i]) => i > 1e-9 || (eta !== 0 && !Number.isFinite(r + i)))
  const bad =
    badTrace(real) ||
    density.some((p) => p[2] < -1e-10) ||
    poles.some((p) => p[1] < 0) ||
    checks.g.status !== 0
  const badInput =
    !raw &&
    (checks.sigma?.status !== 0 ||
      checks.delta?.status !== 0 ||
      [sigma, delta].some(badTrace) ||
      [...markers.sigma, ...markers.delta].some(([, w]) => w < 0))
  if (badInput)
    notes.push(
      'Σ or Δ fails a sampled causality check. Inspect both imaginary parts and the Pick eigenvalues.',
    )
  if (bad)
    notes.push(
      'The calculated G fails a positivity or finite-value check. Thermal interpretation may be invalid.',
    )
  const stats = raw
    ? a.stats
    : [
        ...s.stats.map((v) => ({ ...v, name: 'Σ · ' + v.name })),
        ...d.stats.map((v) => ({ ...v, name: 'Δ · ' + v.name })),
      ]
  const warning = lib.UTF8ToString(lib._warning_text())
  if (warning) notes.push(warning)
  if (m.iterations)
    notes.push(
      'Dynamic input rows describe the starting guess. The live solver residual uses the model’s Matsubara count, independent of plot zoom.',
    )
  return {
    fields,
    extended,
    poles,
    markers,
    zeros,
    occupation,
    moments,
    massS,
    residual,
    stats,
    checks,
    bad,
    badInput,
    notes,
    plane: raster
      ? planeData(
          fn,
          plane,
          domain ?? [-range, range],
          imagDomain ?? [-range * 0.64, range * 0.64],
          planeWidth,
        )
      : undefined,
    text: {
      raw: spectral?.text(),
      sigma: m.iterations || m.frozen?.sigma ? undefined : s.s.text(),
      delta: dmft || m.frozen?.delta ? undefined : d.s.text(),
      dos: lat?.text,
    },
    seed: m.iterations ? s.s.text() : undefined,
    latticeMean: lat?.mean,
    variance: lat?.variance,
    dosMass: lat?.mass,
  }
}
export type Result = ReturnType<typeof compute>
