import { type Model, type Part, type Session, grid, part, pole } from './model'
import data from './presets.json'

export const examples = {
  atom: ['Hubbard atom', 'Two charge excitations at ±U/2'],
  level: ['Isolated level', 'One pole, unit residue'],
  mixed: ['Poles & continuum', 'Bound states outside a triangular band'],
  soft: ['Pseudogap', 'A power-law zero at the Fermi level'],
  saddle: ['Van Hove singularity', 'An integrable logarithmic peak'],
  bcs: ['BCS superconductor', 'Gapped chain with four singular edges'],
  shiba: ['Shiba states', 'Spin-averaged, finite window'],
  rl: ['Resonant level', 'Wide-band Lorentzian, finite window'],
  finite: ['Finite-band impurity', 'Semicircular bath and two bound states'],
  gap: ['Semiconductor', 'An impurity in a hard gap'],
  share: ['Same G, different physics', 'Move a pole from bath to self-energy'],
  square: ['Square lattice', 'A saddle point suppresses the bath'],
  fkMetal: ['Falicov–Kimball · metal', 'Bethe DMFT · U/D = 0.6'],
  fkCritical: ['Falicov–Kimball · critical', 'Bethe DMFT · U/D = 1'],
  fkInsulator: ['Falicov–Kimball · insulator', 'Bethe DMFT · U/D = 1.4'],
  metal: ['Hubbard · metal', 'Bethe IPT-DMFT · U/D = 1.5 · T = 0'],
  insulator: ['Hubbard · Mott insulator', 'Bethe IPT-DMFT · U/D = 4 · T = 0'],
} as const
export type Example = keyof typeof examples
export const exampleKeys = Object.keys(examples) as Example[]
export const datasets = ['metal', 'insulator', 'fkMetal', 'fkInsulator', 'fkCritical'] as const
export function table(c: Part): number[][] {
  if (c.source && datasets.some((x) => x === c.source)) return data[c.source as (typeof datasets)[number]].xy
  return c.xy ?? []
}
export function preset(id: Example = 'atom'): Model {
  const m: Model = {
    name: examples[id][0],
    mode: 'raw',
    raw: [],
    sigma: [],
    delta: [],
    dos: [part('Flat band')],
    beta: 8,
    mu: 0,
    eta: 0.1,
    level: 0,
    hartree: 0,
    range: 2.5,
    lattice: 'Bethe',
    scale: 1,
    equalVariance: false,
    u: 2,
    unit: 'D',
    count: 32,
    probe: 0,
    order: 0,
    iterations: 0,
    seed: 'current',
    mixing: 0.65,
    unrestricted: false,
    source: id,
  }
  switch (id) {
    case 'atom':
      m.raw = [pole(-1, 0.5), pole(1, 0.5)]
      break
    case 'level':
      m.raw = [pole(0.45, 1)]
      break
    case 'mixed':
      m.raw = [
        pole(-3, 0.2),
        {
          ...part('Custom'),
          xy: [
            [-2, 0],
            [0, 0.25],
            [2, 0],
          ],
        },
        pole(3, 0.3),
      ]
      m.range = 4
      break
    case 'soft':
      m.raw = [part('Pseudogap')]
      m.eta = 0.025
      m.range = 1.5
      break
    case 'saddle':
      m.raw = [part('Log peak')]
      m.eta = 0.03
      m.range = 1.5
      break
    case 'bcs':
      m.raw = [part('BCS')]
      m.eta = 0.025
      m.range = 1.5
      break
    case 'shiba': {
      // πρ0=1, α=0.5, Δ=1. Keep only the continuum |E|≤4.
      const alpha = 0.5
      const xy = grid(1, 4, 91).map((e) => {
        const f = (t: number) => t / ((e - 1) * (e + 1) + alpha ** 2 * t * t)
        const ratio = e === 1 ? 1 / (2 * alpha ** 2) + 0.5 : f(e + 1) + f(e - 1)
        return [e, (Math.sqrt(e + 1) * ratio) / (2 * Math.PI)]
      })
      m.raw = [
        pole(-0.6, 0.32),
        pole(0.6, 0.32),
        { ...part('Custom'), name: 'BCS host', xy, p: 0.5, mirror: true },
      ]
      m.range = 4.5
      m.eta = 0.045
      break
    }
    case 'rl':
      m.raw = [part('Lorentzian', 0.25, 1, 0.125)]
      m.eta = 0.02
      m.range = 1.3
      break
    case 'finite':
      m.mode = 'impurity'
      m.delta = [part('Semicircle', 0, 1.25)]
      m.eta = 0.04
      break
    case 'gap':
      m.mode = 'impurity'
      m.delta = [part('Flat band', -1.5, 0.5, 0.5), part('Flat band', 1.5, 0.5, 0.5)]
      m.eta = 0.045
      break
    case 'share':
      m.mode = 'impurity'
      m.delta = [pole(0, 0.5)]
      m.sigma = [pole(0, 0.5)]
      break
    case 'square':
      m.mode = 'dmft'
      m.lattice = 'Square'
      m.range = 1.5
      m.eta = 0.02
      break
    default: {
      const d = data[id]
      m.mode = 'dmft'
      m.beta = 32
      m.eta = 0.035
      m.u = d.u
      m.range = d.u > 2 ? 4 : 2.3
      m.sigma = [
        {
          ...part('Custom'),
          name: 'Continuum',
          source: id,
          mirror: true,
          p: d.power,
          q: id.startsWith('fk') ? 0.5 : 0,
        },
      ]
      if (d.pole) m.sigma.unshift(pole(0, d.pole))
    }
  }
  return m
}

export const defaultAnalysisChart = 'cumulative'

export function initial(): Session {
  return {
    version: 1,
    model: preset(),
    snapshots: [],
    view: 'Overview',
    plane: 'G',
    zoom: {},
    extra: defaultAnalysisChart,
    lesson: 0,
    dark: false,
  }
}

export interface Band {
  xy: number[][]
  p: number
  q: number
  l: number
  r: number
  interpolation?: 'steffen' | 'linear'
  window?: number[]
}
export interface Measure {
  bands: Band[]
  poles: number[][]
}
export function band(xy: number[][], p = 0, q = 0, l = 0, r = 0): Band {
  return { xy, p, q, l, r }
}
export function reflect(b: Band): Band {
  return {
    ...b,
    xy: b.xy
      .slice()
      .reverse()
      .map(([x, y]) => [-x, y]),
    p: b.q,
    q: b.p,
    l: b.r,
    r: b.l,
    window: b.window && [-b.window[1], -b.window[0]],
  }
}

// Shapes other than custom tables use total weight per component. The
// normalization integral is computed in the same representation as G.
export function shape(c: Part): Measure {
  const { kind, e, d, p, q, l, r, gap } = c
  const bands: Band[] = []
  const poles: number[][] = []
  const symmetric = (b: Band) => bands.push(b, reflect(b))
  switch (kind) {
    case 'Pole':
      poles.push([e, 1])
      break
    case 'Custom':
      bands.push({
        ...band(
          table(c).map(([x, y]) => [x + e, y]),
          p,
          q,
          l,
          r,
        ),
        window: c.window?.map((x) => x + e),
        interpolation: c.interpolation,
      })
      break
    case 'Gaussian':
    case 'Lorentzian': {
      const lor = kind === 'Lorentzian'
      const xs = grid(-1, 1, lor ? 241 : 121).map((x) => (lor ? Math.sinh(x * Math.asinh(100)) : x * 7))
      const b = band(xs.map((x) => [x * d, lor ? 1 / (1 + x * x) : Math.exp((-x * x) / 2)]))
      b.interpolation = 'steffen'
      bands.push(b)
      break
    }
    case 'BCS': {
      if (gap <= 0 || gap >= d) throw new Error('Choose a BCS gap between zero and the outer band edge.')
      symmetric({
        ...band(
          grid(gap, d, 25).map((x) => [x, x / Math.sqrt((x + gap) * (x + d))]),
          -0.5,
          -0.5,
        ),
        interpolation: 'steffen',
      })
      break
    }
    case 'Log peak':
      symmetric(
        band(
          [
            [0, 1],
            [d, 1],
          ],
          0,
          0,
          1,
        ),
      )
      break
    case 'Pseudogap':
      symmetric(
        band(
          [
            [0, 1],
            [d, 1],
          ],
          p,
        ),
      )
      break
    case 'Semicircle':
      bands.push(
        band(
          [
            [-d, 1],
            [d, 1],
          ],
          0.5,
          0.5,
        ),
      )
      break
    case 'Flat band':
      bands.push(
        band([
          [-d, 1],
          [d, 1],
        ]),
      )
      break
    case 'Power law':
      bands.push(
        band(
          [
            [-d, 1],
            [d, 1],
          ],
          p,
          q,
          l,
          r,
        ),
      )
      break
  }
  if (kind !== 'Custom') for (const b of bands) for (const row of b.xy) row[0] += e
  if (c.mirror) {
    bands.push(...bands.map(reflect))
    if (kind === 'Pole') poles.push([-e, 1])
  }
  return { bands, poles }
}

// Dimensionless reference DOS for each lattice. The noncompact Gaussian is
// tabulated to 8 standard deviations. Cubic and triangular tables use t=1.
export function lattice(m: Model): Part[] {
  const d = m.scale
  const symmetric = (xy: number[][], p = 0, q = 0, l = 0) => ({
    ...part('Custom'),
    xy,
    p,
    q,
    l,
    mirror: true,
  })
  switch (m.lattice) {
    case 'Bethe':
      return [part('Semicircle', 0, 1, d)]
    case 'Chain':
      return [{ ...part('Power law', 0, 1, d), p: -0.5, q: -0.5 }]
    case 'Square': {
      const xy = grid(0, 1, 81).map((t) => {
        const x = (1 - Math.cos(Math.PI * t)) / 2
        let a = 1,
          b = x
        for (let i = 0; i < 12; i++) [a, b] = [(a + b) / 2, Math.sqrt(a * b)]
        return [d * x, x ? 1 / (Math.PI * a * Math.log(4 / x)) : 2 / Math.PI ** 2]
      })
      return [symmetric(xy, 0, 0, 1), symmetric(xy.map(([x, y]) => [x, y * Math.log(4)]))]
    }
    case 'Cubic':
      return [symmetric(data.cubic.map(([x, y]) => [(x * d) / 6, y]))]
    case 'Triangular':
      return [{ ...part('Custom'), xy: data.triangular.map(([x, y]) => [(x * d) / 4.5, y]) }]
    case 'Hypercubic':
      return [symmetric(grid(0, 8, 201).map((x) => [x * d, Math.exp((-x * x) / 2)]))]
    case 'Custom':
      return m.dos
  }
}
