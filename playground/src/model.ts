export type Mode = 'raw' | 'impurity' | 'dmft'
export type Pair = [number, number]
export type ZoomAxis = 'x' | 'y' | 'xy'
export type Triple = [number, number, number]
export type Target = 'raw' | 'sigma' | 'delta' | 'dos'
export type Chart =
  | 'density'
  | 'real'
  | 'iw'
  | 'tau'
  | 'plane'
  | 'time'
  | 'cumulative'
  | 'resolution'
  | 'tail'
  | 'sigma'
  | 'delta'
  | 'weiss'
  | 'dos'
  | 'kernel'
export type Plane = 'G' | '1/G' | 'Σ' | 'Δ'
export type Lattice = 'Bethe' | 'Chain' | 'Square' | 'Cubic' | 'Hypercubic' | 'Triangular' | 'Custom'
export const shapes = [
  'Pole',
  'Flat band',
  'Semicircle',
  'Gaussian',
  'Lorentzian',
  'Power law',
  'Pseudogap',
  'Log peak',
  'BCS',
  'Custom',
] as const
export type Kind = (typeof shapes)[number]
export interface Part {
  kind: Kind
  name?: string
  e: number
  w: number
  d: number
  p: number
  q: number
  l: number
  r: number
  gap: number
  off?: boolean
  mirror?: boolean
  xy?: number[][]
  interpolation?: 'steffen' | 'linear'
  window?: Pair
  source?: string
}
export interface ModelInputs {
  mode: Mode
  name: string
  raw: Part[]
  sigma: Part[]
  delta: Part[]
  dos: Part[]
  beta: number
  mu: number
  eta: number
  level: number
  hartree: number
  range: number
  lattice: Lattice
  scale: number
  equalVariance: boolean
  u: number
  unrestricted: boolean
  unit: string
  count: number
  probe: number
  order: number
  iterations: number
  seed: 'metal' | 'insulator' | 'current'
  mixing: number
  source?: string
  imported?: boolean
  data?: { chart: Chart; rows: Triple[]; name: string; scale?: number }
}
export interface Model extends ModelInputs {
  frozen?: { input: ModelInputs; delta: boolean; sigma: boolean }
}
export type View = 'Overview' | 'Analysis' | 'Explore'
export interface Session {
  version: 1
  model: Model
  snapshots: Model[]
  view: View
  plane: Plane
  zoom: Partial<Record<Chart, Pair>>
  zoomY?: Partial<Record<Chart, Pair>>
  zoomAxes?: Partial<Record<Chart, ZoomAxis>>
  lesson: number
  extra: Chart
  dark: boolean
  bare?: boolean
  other?: Chart
  analysis?: {
    kind: 'tau' | 'iw' | 'real'
    frac: number
    damped: boolean
    partial: boolean
    correct: boolean
  }
}

export function part(kind: Kind, e = 0, w = 1, d = 1): Part {
  const c: Part = { kind, e, w, d, p: kind === 'Pseudogap' ? 0.5 : 0, q: 0, l: 0, r: 0, gap: 0.35 }
  if (kind === 'Custom')
    c.xy = [
      [-1, 0],
      [0, 1],
      [1, 0],
    ]
  return c
}
export const pole = (e: number, w: number) => part('Pole', e, w)
// Preserve the exact boundaries required by imaginary time and band windows.
export const grid = (a: number, b: number, n: number) =>
  Array.from({ length: n }, (_, i) => (i === n - 1 ? b : a + (b - a) * (i / (n - 1))))
export const fmt = (x: number, digits = 4) =>
  !Number.isFinite(x) ? '—' : Math.abs(x) < 1e-13 ? '0' : +x.toPrecision(digits) + ''
export const clamp = (x: number, a: number, b: number) => Math.max(a, Math.min(x, b))
export const modes: Record<Mode, string> = { raw: 'Raw', impurity: 'Single impurity', dmft: 'DMFT' }
export const latticeNames: Lattice[] = [
  'Bethe',
  'Chain',
  'Square',
  'Cubic',
  'Hypercubic',
  'Triangular',
  'Custom',
]
export const targetNames: Record<Target, string> = {
  raw: 'Spectrum',
  sigma: 'Self-energy',
  delta: 'Hybridization',
  dos: 'Lattice DOS',
}
export function activeParts(m: Model) {
  return m.mode === 'raw'
    ? m.raw
    : [...m.sigma, ...(m.mode === 'impurity' ? m.delta : m.lattice === 'Custom' ? m.dos : [])]
}
