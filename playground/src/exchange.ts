import { deflateSync, inflateSync, strFromU8, strToU8 } from 'fflate'
import { z } from 'zod'
import {
  grid,
  latticeNames,
  modes,
  part,
  pole,
  shapes,
  type Model,
  type Part,
  type Session,
  type Triple,
} from './model'
import { datasets, type Measure } from './presets'

const num = z.number().finite()
const pair = z.tuple([num, num])
const interval = pair.refine(([a, b]) => b > a, 'Expected increasing endpoints')
const component = z.object({
  kind: z.enum(shapes),
  name: z.string().optional(),
  e: num,
  w: num,
  d: num.positive(),
  p: num,
  q: num,
  l: num.int(),
  r: num.int(),
  gap: num,
  off: z.boolean().optional(),
  mirror: z.boolean().optional(),
  xy: z.array(pair).min(2).max(100000).optional(),
  interpolation: z.enum(['steffen', 'linear']).optional(),
  window: interval.optional(),
  source: z.enum(datasets).optional(),
})
const chart = z.enum([
  'density',
  'real',
  'iw',
  'tau',
  'plane',
  'time',
  'cumulative',
  'resolution',
  'tail',
  'sigma',
  'delta',
  'weiss',
  'dos',
  'kernel',
])
const components = z.array(component).max(4096)
const inputs = z
  .object({
    mode: z.enum(Object.keys(modes) as [Model['mode'], ...Model['mode'][]]),
    name: z.string(),
    raw: components,
    sigma: components,
    delta: components,
    dos: components,
    beta: num.positive().max(10000),
    mu: num,
    eta: num.nonnegative(),
    level: num,
    hartree: num,
    range: num.positive(),
    lattice: z.enum(latticeNames),
    scale: num.positive(),
    equalVariance: z.boolean(),
    u: num,
    unrestricted: z.boolean(),
    unit: z.string().max(20),
    count: num.int().min(2).max(512),
    probe: num,
    order: num.int().min(0).max(2),
    iterations: num.int().min(0).max(400),
    seed: z.enum(['metal', 'insulator', 'current']),
    mixing: num.positive().max(1),
    source: z.string().optional(),
    imported: z.boolean().optional(),
    data: z
      .object({
        chart,
        rows: z.array(z.tuple([num, num, num])).max(100000),
        name: z.string(),
        scale: num.optional(),
      })
      .optional(),
  })
  .refine(
    (m) => !m.iterations || (m.mode === 'dmft' && m.lattice === 'Bethe' && m.mu === 0 && m.hartree === 0),
    'Live iterations require a centered Bethe model',
  )
const model = inputs
  .safeExtend({ frozen: z.object({ input: inputs, delta: z.boolean(), sigma: z.boolean() }).optional() })
  .refine(
    (m) => !m.frozen || (m.mode === 'impurity' && m.frozen.input.mode === 'dmft'),
    'Expected frozen DMFT input for a single impurity',
  )
const schema = z.object({
  version: z.literal(1),
  model,
  snapshots: z.array(model).max(8),
  view: z.enum(['Overview', 'Analysis', 'Explore']),
  plane: z.enum(['G', '1/G', 'Σ', 'Δ']),
  zoom: z.partialRecord(chart, interval),
  zoomY: z.partialRecord(chart, interval).optional(),
  zoomAxes: z.partialRecord(chart, z.enum(['x', 'y', 'xy'])).optional(),
  lesson: num.int().min(0).max(7),
  extra: chart,
  dark: z.boolean(),
  bare: z.boolean().optional(),
  other: chart.optional(),
  analysis: z
    .object({
      kind: z.enum(['tau', 'iw', 'real']),
      frac: num.min(0).max(1),
      damped: z.boolean(),
      partial: z.boolean(),
      correct: z.boolean(),
    })
    .optional(),
})
export function readSession(json: string): Session {
  const parsed = schema.safeParse(JSON.parse(json))
  if (!parsed.success)
    throw new Error(
      'Invalid experiment: ' + parsed.error.issues[0].path.join('.') + ' ' + parsed.error.issues[0].message,
    )
  return parsed.data
}
export function hasPrivateData(s: Session) {
  return [s.model, ...s.snapshots]
    .flatMap((m) => (m.frozen ? [m, m.frozen.input] : [m]))
    .some((m) => m.imported || m.data || [...m.raw, ...m.sigma, ...m.delta, ...m.dos].some((c) => c.xy))
}
export function link(s: Session, url: string) {
  const content = strToU8(JSON.stringify(s))
  const bytes = content.length <= 2_000_000 ? deflateSync(content, { level: 9 }) : undefined
  if (!bytes || bytes.length > 12000)
    throw new Error('This experiment is too large for a reliable URL. Share the JSON file instead.')
  return (
    url.split('#')[0] +
    '#experiment=' +
    btoa(String.fromCharCode(...bytes))
      .replaceAll('+', '-')
      .replaceAll('/', '_')
  )
}
export function fromHash(hash: string) {
  const token = hash.slice('#experiment='.length)
  if (!hash.startsWith('#experiment=') || token.length > 16000) throw new Error('Invalid experiment link')
  const bytes = Uint8Array.from(atob(token.replaceAll('-', '+').replaceAll('_', '/')), (c) => c.charCodeAt(0))
  return readSession(strFromU8(inflateSync(bytes, { out: new Uint8Array(2_000_000) })))
}

export function writeMeasure(s: Measure, unit?: string) {
  const lines = [`zeleno-spectrum-v2 scalar 1 ${s.bands.length} ${s.poles.length} ${unit ? 1 : 0}`]
  if (unit) lines.push(`"unit" ${JSON.stringify(unit)}`)
  for (const b of s.bands) {
    const [a, z] = b.window ?? [b.xy[0][0], b.xy.at(-1)![0]]
    lines.push(`band ${b.xy.length} ${b.interpolation ?? 'linear'} ${b.p} ${b.q} ${a} ${z} ${b.l} ${b.r}`)
    for (const [x, y] of b.xy) lines.push(`${x} ${y} 0`)
  }
  lines.push('poles')
  for (const [x, w] of s.poles) lines.push(`${x} ${w} 0`)
  return lines.join('\n') + '\n'
}

export function readMeasure(text: string): Measure {
  const lines = text.trim().split(/\r?\n/)
  let i = 0
  const next = () => (lines[i++] ?? '').trim().split(/\s+/)
  const [type, kind, dim, nb, np, nm] = next()
  if (!['zeleno-spectrum-v1', 'zeleno-spectrum-v2'].includes(type) || kind !== 'scalar' || dim !== '1')
    throw new Error('Expected a scalar Zeleno spectrum')
  const count = (v: string, max = 100000) => num.nonnegative().int().max(max).parse(+v)
  i += count(nm)
  function row() {
    const [x, y, im, ...extra] = next().map(Number)
    if (im !== 0 || extra.length || !Number.isFinite(x + y))
      throw new Error(`Expected a real scalar weight at line ${i}`)
    return [x, y]
  }
  const bands = Array.from({ length: count(nb, 4096) }, () => {
    const fields = next()
    const [tag, n, method, p, q, a, b, l = '0', r = '0'] = fields
    if (tag !== 'band' || fields.length !== (type.endsWith('v1') ? 7 : 9) || count(n) < 2)
      throw new Error('Expected a valid band header and at least two knots')
    const xy = Array.from({ length: count(n) }, row)
    checkGrid(xy)
    return {
      xy,
      p: num.parse(+p),
      q: num.parse(+q),
      l: num.int().parse(+l),
      r: num.int().parse(+r),
      interpolation: z.enum(['linear', 'steffen']).parse(method),
      window: interval.parse([+a, +b]),
    }
  })
  if (next()[0] !== 'poles') throw new Error('Missing poles header')
  const poles = Array.from({ length: count(np) }, row)
  if (i !== lines.length) throw new Error('Extra lines after spectrum')
  return { bands, poles }
}
export function toParts(s: Measure): Part[] {
  return [
    ...s.poles.map(([x, w]) => pole(x, w)),
    ...s.bands.map((b) => ({ ...part('Custom'), ...b, window: b.window as [number, number] | undefined })),
  ]
}

export function rows(text: string) {
  const out: number[][] = []
  for (const [i, line] of text.split(/\r?\n/).entries()) {
    const str = line.split('#')[0].trim()
    if (!str) continue
    const fields = str.split(/\s*[,;]\s*|\s+/)
    if (!out.length && /^[a-zA-Zωτ]/.test(fields[0]) && !/^(nan|inf)/i.test(str)) continue
    const values = fields.map(Number)
    if (
      !fields.every(Boolean) ||
      !values.every(Number.isFinite) ||
      values.length < 2 ||
      values.length > 3 ||
      (out.length && values.length !== out[0].length)
    )
      throw new Error(`Line ${i + 1}: expected two or three consistent finite numeric columns`)
    out.push(values)
  }
  if (!out.length || out.length > 100000) throw new Error('Supply 1–100,000 rows')
  return out
}
export function checkGrid(xy: number[][]) {
  if (xy.some(([x], i) => i && x <= xy[i - 1][0])) throw new Error('Coordinates must be strictly increasing.')
}
export function sampled(rows: Triple[], domain: 'real' | 'tau' | 'iw', scale: number) {
  const full =
    domain === 'iw'
      ? [
          ...rows
            .slice()
            .reverse()
            .map(([x, re, im]) => [-x, re, -im]),
          ...rows,
        ]
      : rows
  return `# zeleno-v1 ${domain} fermion ${scale}\n` + full.map((row) => row.join(' ')).join('\n') + '\n'
}
export function validateMesh(domain: string, scale: number, coords: number[]) {
  if (domain === 'iw') {
    const first = Math.round(((coords[0] * scale) / Math.PI - 1) / 2)
    const expected = grid(first, first + coords.length - 1, Math.max(2, coords.length))
    if (
      coords.some(
        (x, i) => Math.abs(x - ((2 * expected[i] + 1) * Math.PI) / scale) > 1e-8 * Math.max(1, Math.abs(x)),
      )
    )
      throw new Error('The frequencies do not match the declared fermionic β.')
  }
  if (domain === 'tau' && (coords[0] < 0 || coords.at(-1)! > scale))
    throw new Error('Imaginary times must lie in [0, β].')
}
