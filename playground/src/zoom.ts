import { clamp, type Chart, type Model, type Pair, type Session } from './model'
import type { Result } from './engine'

export const energyCharts: Chart[] = [
  'density',
  'real',
  'sigma',
  'delta',
  'dos',
  'weiss',
  'cumulative',
  'kernel',
]
const maxFrequencies = 4096
const maxPeriods = 16

// Bound expensive transforms independently of the model's initial display range.
export function limits(c: Chart, m: Model): Pair {
  switch (c) {
    case 'time':
      return [0, (16 * 24) / m.range]
    case 'tau':
      return [-maxPeriods * m.beta, maxPeriods * m.beta]
    case 'iw':
    case 'tail':
      return [0, ((2 * maxFrequencies - 1) * Math.PI) / m.beta]
    case 'resolution':
      return [Math.log10(m.range) - 10, Math.log10(m.range) + 6]
    default:
      return [-Infinity, Infinity]
  }
}

// Preserve the anchor's position, shifting the interval only at a physical or
// computational limit (for example t >= 0 for the retarded response).
export function scaleDomain(
  [a, b]: Pair,
  factor: number,
  anchor: number,
  [lo, hi]: Pair = [-Infinity, Infinity],
): Pair | undefined {
  const width = Math.min(factor * (b - a), hi - lo)
  if (!Number.isFinite(width) || width <= 0 || width === b - a) return
  if (width < b - a && width < Math.max(Math.abs(a), Math.abs(b), 1e-12) * 1e-11) return
  if (width === hi - lo) return [lo, hi]
  const start = clamp(anchor + (a - anchor) * factor, lo, hi - width)
  const end = Math.min(hi, start + width)
  if (Number.isFinite(start) && Number.isFinite(end) && end > start) return [start, end]
}

export function widerDomain(range: Pair, bounds: Pair = [-Infinity, Infinity]): Pair | undefined {
  if (range[1] - range[0] >= bounds[1] - bounds[0]) return
  return scaleDomain(range, 2, (range[0] + range[1]) / 2, bounds)
}

// Clamp the translation as a whole so reaching a boundary never shrinks the view.
export function panDomain(
  [a, b]: Pair,
  delta: number,
  [lo, hi]: Pair = [-Infinity, Infinity],
): Pair | undefined {
  if (!delta || b - a >= hi - lo) return
  const shift = clamp(delta, lo - a, hi - b)
  if (!shift) return
  const start = Math.max(lo, a + shift)
  const end = Math.min(hi, b + shift)
  if (Number.isFinite(end - start) && end > start) return [start, end]
}

// An enlarged plot needs more samples, not a change to the physical model.
// Share the expensive real-axis evaluations across plots, but keep independent axes.
export function sampling(m: Model, zoom: Session['zoom'] = {}) {
  let energy = m.range
  for (const c of energyCharts) {
    const interval = zoom[c]
    if (interval) energy = Math.max(energy, Math.abs(interval[0]), Math.abs(interval[1]))
  }
  const last = Math.max(zoom.iw?.[1] ?? 0, zoom.tail?.[1] ?? 0)
  const count = clamp(Math.ceil(((last * m.beta) / Math.PI + 1) / 2 - 1e-10), m.count, maxFrequencies)
  const time = clamp(zoom.time?.[1] ?? 0, 24 / m.range, limits('time', m)[1])
  const [lo, hi] = limits('resolution', m)
  const h = Math.log10(m.range)
  const logMin = clamp(zoom.resolution?.[0] ?? h - 3, lo, h - 3)
  const logMax = clamp(zoom.resolution?.[1] ?? h, h, hi)
  return { energy, count, time, logMin, logMax }
}

// A zoomed frequency trace can share a grid with other plots. Keep their
// original samples and integration limits until their own axes expand.
export function traceRows(v: Result, field: keyof Result['fields'], domain?: Pair) {
  const rows = v.fields[field]
  const extra = v.extended[field]
  if (!domain || !extra || !rows.length) return rows
  const coordinate = field === 'resolution' ? Math.log10 : (x: number) => x
  return domain[0] < coordinate(rows[0][0]) || domain[1] > coordinate(rows.at(-1)![0]) ? extra : rows
}

// Repeat the two one-sided limits separately; a line joining them would
// invent a continuous transition at the fermionic jump.
export function extendTau(points: Pair[], domain?: Pair): Pair[] {
  const beta = points.at(-1)?.[0]
  if (!domain || !beta || (domain[0] >= 0 && domain[1] <= beta)) return points
  const first = Math.max(-maxPeriods, Math.floor(domain[0] / beta))
  const last = Math.min(maxPeriods, Math.ceil(domain[1] / beta))
  const result: Pair[] = []
  for (let k = first; k < last; k++) {
    if (k > first) result.push([k * beta, NaN])
    for (const [t, g] of points) result.push([k * beta + t, k % 2 ? -g : g])
  }
  return result
}
