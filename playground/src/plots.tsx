import { useId, useMemo, useRef, useState, useEffect, useEffectEvent, type PointerEvent } from 'react'
import { ChevronDown, Download, Maximize2, Minimize2, RotateCcw, ZoomOut } from 'lucide-react'
import { type Result } from './engine'
import { Term, chartDefinition } from './definitions'
import {
  clamp,
  fmt,
  type Chart,
  type Model,
  type Pair,
  type Plane,
  type Triple,
  type Target,
  type Session,
  type ZoomAxis,
} from './model'
import type { AxisSelection } from './axes'
import { energyCharts, extendTau, limits, panDomain, scaleDomain, traceRows, widerDomain } from './zoom'

export const chartInfo: Record<Chart, [string, string, string]> = {
  density: ['Spectral density', 'A(ω)', 'ω'],
  real: ['Retarded', 'Gᴿ(ω)', 'ω'],
  iw: ['Matsubara', 'G(iωₙ)', 'ωₙ'],
  tau: ['Imaginary time', 'G(τ)', 'τ'],
  plane: ['Complex plane', 'G(z)', 'Re z'],
  time: ['Real time', 'Gᴿ(t)', 't'],
  cumulative: ['Cumulative weight', 'N(E)', 'E'],
  resolution: ['Resolution scaling', 'log₁₀ Aη', 'log₁₀ h'],
  tail: ['High-frequency tail', 'zᴷ⁺¹ Gᵣₑₛ', 'ωₙ'],
  sigma: ['Self-energy', 'Σ(ω)', 'ω'],
  delta: ['Hybridization', 'Δ(ω)', 'ω'],
  weiss: ['Weiss field', 'G₀(ω)', 'ω'],
  dos: ['Lattice density', 'ρ₀(E)', 'E'],
  kernel: ['Spectral kernel', 'K(E)', 'E'],
}
export const colors = [
  '#008675',
  '#8956d7',
  '#dd722e',
  '#3176dd',
  '#c53882',
  '#63768b',
  '#8e8d1a',
  '#248cb4',
  '#cb473e',
  '#966747',
  '#428952',
]
const darkColors = [
  '#45dfc1',
  '#bc9aff',
  '#ffab66',
  '#76adff',
  '#ff89b8',
  '#b9ccdb',
  '#dddf61',
  '#59c4f9',
  '#ff907c',
  '#e1b481',
  '#8fd389',
]
export function chartsFor(mode: Model['mode']): Chart[] {
  return [
    'density',
    'real',
    'iw',
    'tau',
    'plane',
    'time',
    'cumulative',
    'resolution',
    'tail',
    ...(mode === 'raw' ? [] : (['sigma', 'delta', 'weiss'] as Chart[])),
    ...(mode === 'dmft' ? (['dos'] as Chart[]) : []),
  ]
}
export interface Hover {
  chart: Chart
  x: number
  y: number
  pos: Pair
}
export interface Plots {
  m: Model
  v: Result
  snaps: Result[]
  plane: Plane
  dark: boolean
  zoom: Session['zoom']
  zoomY?: Session['zoomY']
  zoomAxes?: Session['zoomAxes']
  configure?: (selection: AxisSelection) => void
  hover?: Hover
  setHover?: (h?: Hover) => void
  setZoom?: (c: Chart, x?: Pair, y?: Pair, axis?: ZoomAxis) => void
  drag?: (target: Target, index: number, x: number, w: number) => void
  selectPlane?: (p: Plane) => void
  expand?: (c?: Chart) => void
  exportChart?: (c: Chart) => void
  expanded?: boolean
  kernel?: { kind: 'tau' | 'iw' | 'real'; point: number }
  showPartial?: boolean
  tailCorrect?: boolean
  showBare?: boolean
  damped?: boolean
}
export interface Appearance {
  grid: boolean
  legend: boolean
  labels: boolean
  transparent: boolean
  fontSize: number
  stroke: number
  mono: boolean
  inward: boolean
}
export const normal: Appearance = {
  grid: true,
  legend: true,
  labels: true,
  transparent: false,
  fontSize: 11,
  stroke: 2.1,
  mono: false,
  inward: false,
}
type Series = { label: string; color: number; points: Pair[]; dash?: boolean; dots?: boolean; fill?: boolean }
const log = (a: number) => (a > 0 ? Math.log10(a) : NaN)
const sameEnergy = (a: Chart) => a === 'plane' || energyCharts.includes(a)
function kernel(x: number, kind: 'tau' | 'iw' | 'real', point: number, m: Model) {
  if (kind === 'tau') {
    const period = point === m.beta ? 0 : Math.floor(point / m.beta)
    const t = point - period * m.beta
    return (
      ((period % 2 ? -1 : 1) * Math.exp(x >= 0 ? -t * x : (m.beta - t) * x)) /
      (1 + Math.exp(-m.beta * Math.abs(x)))
    )
  }
  if (kind === 'iw') return point / (point * point + x * x)
  return (point - x) / ((point - x) ** 2 + m.eta ** 2)
}
function fourierTrace(m: Model, v: Result, correct: boolean): Pair[] {
  return v.fields.tau.map(([t]) => [
    t,
    v.fields.iw.reduce(
      (a, [w, r, i]) =>
        a + (2 / m.beta) * (r * Math.cos(t * w) + (i + (correct ? v.moments[0] / w : 0)) * Math.sin(t * w)),
      correct ? -v.moments[0] / 2 : 0,
    ),
  ])
}
function seriesFor(c: Chart, p: Plots, domain?: Pair) {
  const { m, v } = p
  const series: Series[] = []
  const add = (label: string, color: number, points: Pair[], opts: Partial<Series> = {}) =>
    series.push({ label, color, points, ...opts })
  if (c === 'plane') return series
  const field = c === 'kernel' ? 'density' : c
  const rows = traceRows(v, field, domain)
  const column = (i: number, rs: Triple[] = rows) => rs.map((t) => [t[0], t[i]] as Pair)
  let col = 1
  if (c === 'density') {
    add(m.eta ? 'Aη' : 'A', 0, column(1), { fill: true })
    if (m.eta && p.showBare && rows.some((r) => r[2])) add('Bare', 2, column(2), { dash: true })
  } else if (c === 'resolution') {
    add(
      'log Aη',
      0,
      rows.map(([x, y]) => [log(x), log(y)]),
    )
    if (rows.some((r) => r[2] > 0))
      add(
        'log W',
        1,
        rows.map(([x, , y]) => [log(x), log(y)]),
      )
  } else if (c === 'kernel') {
    const { kind, point } = p.kernel ?? { kind: 'iw', point: Math.PI / m.beta }
    add(
      'Kernel',
      1,
      rows.map(([x]) => [x, kernel(x, kind, point, m)]),
    )
    add(
      m.eta ? '× Aη' : '× A',
      0,
      rows.map(([x, a]) => [x, a * kernel(x, kind, point, m)]),
      { fill: true },
    )
  } else if (c === 'tau' || c === 'cumulative' || c === 'dos') {
    add(chartInfo[c][1], 0, c === 'tau' ? extendTau(column(1), domain) : column(1), { fill: true })
    if (c === 'tau' && p.showPartial)
      add('Partial sum', 2, extendTau(fourierTrace(m, v, !!p.tailCorrect), domain), { dash: true })
  } else {
    const opts = { dots: c === 'iw' || c === 'tail' }
    add('Re', 0, column(1), opts)
    add('Im', 1, column(2), opts)
    if (c === 'time' && p.damped && v.text.raw)
      add(
        'Im · exp(−ηt)',
        2,
        rows.map(([t, , y]) => [t, y * Math.exp(-m.eta * t)]),
        { dash: true },
      )
    col = 2
  }
  if (m.data?.chart === c) {
    add('Data', 3, column(1, m.data.rows), { dots: true, dash: true })
    if (col === 2) add('Data Im', 2, column(2, m.data.rows), { dots: true, dash: true })
  }
  if (c !== 'kernel' && c !== 'resolution')
    p.snaps.forEach((s, i) => {
      const points = column(col, traceRows(s, field, domain))
      add(`S${i + 1}${col === 2 ? ' Im' : ''}`, i + 2, c === 'tau' ? extendTau(points, domain) : points, {
        dash: true,
      })
    })
  return series
}
function bounds(values: number[], pad = 0.08): Pair {
  let lo = Infinity,
    hi = -Infinity
  for (const x of values)
    if (Number.isFinite(x)) {
      lo = Math.min(lo, x)
      hi = Math.max(hi, x)
    }
  if (!Number.isFinite(lo)) return [-1, 1]
  const d = hi - lo || Math.max(Math.abs(hi), 1)
  return [lo - d * (lo === hi ? 0.5 : pad), hi + d * (lo === hi ? 0.5 : pad)]
}
function plotView(c: Chart, p: Plots, domain = p.zoom[c]) {
  const { m, v } = p
  const ss = seriesFor(c, p, domain)
  let autoX: Pair = [-m.range, m.range]
  if (c !== 'plane') {
    // The reset range is determined by the original traces, even when a
    // different plot has requested extra samples on the same grid.
    const key = c === 'kernel' ? 'density' : c
    const traces = [v.fields[key]]
    if (c !== 'kernel' && c !== 'resolution') for (const s of p.snaps) traces.push(s.fields[key])
    if (m.data?.chart === c) traces.push(m.data.rows)
    const edges = traces.flatMap((t) => (t.length ? [t[0][0], t.at(-1)![0]] : []))
    autoX = bounds(c === 'resolution' ? edges.map(log) : edges, 0)
  }
  const xd = domain ?? autoX
  const ys = ss.flatMap((s) => s.points.filter((t) => t[0] >= xd[0] && t[0] <= xd[1]).map((t) => t[1]))
  const lines = c === 'density' || c === 'sigma' || c === 'delta' || c === 'dos' ? v.markers[c] : []
  // When the continuum vanishes the vertical scale can show actual residues.
  const weights = c === 'density' && !m.eta && lines.length > 0 && ys.every((y) => !y)
  if (weights) for (const [, w] of lines) ys.push(w)
  if (c !== 'resolution') ys.push(0)
  const autoY: Pair = c === 'plane' ? [-m.range * 0.64, m.range * 0.64] : bounds(ys)
  const yd = p.zoomY?.[c] ?? autoY
  return { ss, xd, yd, autoX, autoY, weights, lines }
}
function ticks([lo, hi]: Pair, n: number) {
  const step = (hi - lo) / Math.max(1, n),
    scale = 10 ** Math.floor(Math.log10(step))
  const h = ([1, 2, 2.5, 5, 10].find((f) => scale * f >= step * (1 - 1e-12)) || 10) * scale
  const arr: number[] = []
  for (let i = 0; i < 24; i++) {
    const x = (Math.ceil(lo / h - 1e-9) + i) * h
    if (x > hi + h * 1e-8) break
    arr.push(x)
  }
  return arr
}
// Four significant digits can collapse neighboring ticks after a deep zoom.
function tickLabel(x: number) {
  return String(+x.toPrecision(13))
}
function closest(points: Pair[], x: number) {
  let a = 0,
    b = points.length - 1
  while (b - a > 1) {
    const mid = (a + b) >> 1
    if (points[mid][0] < x) a = mid
    else b = mid
  }
  return Math.abs(x - points[a][0]) < Math.abs(x - points[b][0]) ? points[a] : points[b]
}
const phaseStops = [
  '#ef6386',
  '#ec9154',
  '#d8c757',
  '#40d4a0',
  '#20bed1',
  '#4d93ec',
  '#8f69ea',
  '#d766d5',
  '#ef6386',
]
export const phaseGradient = `linear-gradient(90deg,${phaseStops.join(',')})`
export function colorPlane(field: NonNullable<Result['plane']>) {
  const canvas = document.createElement('canvas')
  const { width: w, height: h, values } = field
  canvas.width = w
  canvas.height = h
  const ctx = canvas.getContext('2d')!,
    image = ctx.createImageData(w, h)
  const stops = phaseStops.map((c) => [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16)))
  for (let i = 0; i < w * h; i++) {
    const a = values[i * 2],
      b = values[i * 2 + 1]
    const phase = (Math.atan2(b, a) / Math.PI + 1) * 4 || 0,
      k = Math.min(7, Math.floor(phase))
    const r = Math.log2(Math.hypot(a, b) + 1e-12)
    const contours = 0.9 + 0.1 * (r - Math.floor(r)) - 0.16 * Math.exp(-Math.abs(Math.sin(r * Math.PI)) * 24)
    const luminance = (0.85 + 0.29 * Math.tanh(r * 0.6)) * contours
    for (let j = 0; j < 3; j++) {
      const base = stops[k][j] + (phase - k) * (stops[k + 1][j] - stops[k][j])
      image.data[i * 4 + j] = base * luminance + Math.max(0, r - 2) * 14
    }
    image.data[i * 4 + 3] = 255
  }
  ctx.putImageData(image, 0, 0)
  return canvas.toDataURL()
}
function domainValue(field: NonNullable<Result['plane']>, x: number, y: number): Pair {
  const i = clamp(Math.floor(x * field.width), 0, field.width - 1),
    j = clamp(Math.floor(y * field.height), 0, field.height - 1)
  const p = (j * field.width + i) * 2
  return [field.values[p], field.values[p + 1]]
}
export function Legend({ series, dark }: { series: Series[]; dark: boolean }) {
  return (
    <div className="legend">
      {series.map((s) => (
        <span key={s.label}>
          <i
            style={{
              borderColor: (dark ? darkColors : colors)[s.color],
              borderTopStyle: s.dash ? 'dashed' : 'solid',
            }}
          />
          {s.label}
        </span>
      ))}
    </div>
  )
}
type Axis = 'x' | 'y'
function ScaleBar({
  axis,
  c,
  p,
  domain,
  from,
  to,
  box,
}: {
  axis: Axis
  c: Chart
  p: Plots
  domain: Pair
  from: number
  to: number
  box: { x: number; y: number; width: number; height: number }
}) {
  const bar = useRef<SVGRectElement>(null)
  const drag = useRef<{ id: number; pixel: number; range: Pair; previous?: Pair; moved: boolean } | null>(
    null,
  )
  const horizontal = axis === 'x'
  const bounds = horizontal ? limits(c, p.m) : undefined
  function apply(range?: Pair) {
    if (horizontal) p.setZoom?.(c, range, p.zoomY?.[c])
    else p.setZoom?.(c, p.zoom[c], range)
  }
  const wheel = useEffectEvent((e: WheelEvent) => {
    if (e.ctrlKey || e.metaKey || drag.current) return
    const delta = horizontal && Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : e.deltaY
    if (!delta) return
    e.preventDefault()
    const rect = bar.current!.getBoundingClientRect()
    const pixel = horizontal ? e.clientX - rect.left : e.clientY - rect.top
    const fraction = clamp((pixel - from) / (to - from), 0, 1)
    const anchor = domain[0] + fraction * (domain[1] - domain[0])
    const unit = e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 300 : 1
    const next = scaleDomain(domain, 2 ** clamp((delta * unit) / 300, -1, 1), anchor, bounds)
    if (next) apply(next)
  })
  useEffect(() => {
    // Only the two scale strips consume scrolling; the rest of the plot
    // keeps the browser's normal page scrolling and trackpad gestures.
    const el = bar.current!
    // Some mobile browsers apply touch-action to the SVG root only.
    const touch = (e: TouchEvent) => {
      if (e.cancelable && e.touches.length === 1) e.preventDefault()
    }
    el.addEventListener('wheel', wheel, { passive: false })
    el.addEventListener('touchmove', touch, { passive: false })
    return () => {
      el.removeEventListener('wheel', wheel)
      el.removeEventListener('touchmove', touch)
    }
  }, [])
  function move(e: PointerEvent<SVGRectElement>) {
    e.stopPropagation()
    const d = drag.current
    if (!d || d.id !== e.pointerId) return
    const delta = horizontal ? d.pixel - e.clientX : e.clientY - d.pixel
    if (!d.moved && Math.abs(delta) < 3) return
    d.moved = true
    if (delta === 0) return apply(d.previous)
    // Measure from pointer-down, so reversing a drag is independent of
    // event rate, changing tick widths and delayed worker responses.
    const [a, b] = d.range
    const anchor = a <= 0 && b >= 0 ? 0 : (a + b) / 2
    const next = scaleDomain(d.range, 2 ** clamp(delta / 120, -8, 8), anchor, bounds)
    if (next) apply(next)
    else if (delta > 0) apply(d.previous)
  }
  return (
    <rect
      ref={bar}
      data-axis={axis}
      {...box}
      rx={4}
      onPointerEnter={() => p.setHover?.()}
      onPointerDown={(e) => {
        e.stopPropagation()
        if (e.button !== 0 || !e.isPrimary) return
        drag.current = {
          id: e.pointerId,
          pixel: horizontal ? e.clientX : e.clientY,
          range: domain,
          previous: horizontal ? p.zoom[c] : p.zoomY?.[c],
          moved: false,
        }
        e.currentTarget.setPointerCapture(e.pointerId)
      }}
      onPointerMove={move}
      onPointerUp={(e) => {
        e.stopPropagation()
        if (drag.current?.id === e.pointerId) drag.current = null
      }}
      onLostPointerCapture={() => {
        drag.current = null
      }}
      onDoubleClick={(e) => {
        e.stopPropagation()
        apply()
      }}
    >
      <title>{`Drag ${horizontal ? 'right' : 'up'} to zoom in, ${horizontal ? 'left' : 'down'} to zoom out. Scroll to zoom at the pointer. Double-click to reset ${axis.toUpperCase()}.`}</title>
    </rect>
  )
}

export function Graph({
  p,
  c,
  width,
  height,
  appearance = normal,
  paper = false,
  domain,
  view,
  letter,
}: {
  p: Plots
  c: Chart
  width: number
  height: number
  appearance?: Appearance
  paper?: boolean
  domain?: Pair
  view?: ReturnType<typeof plotView>
  letter?: string
}) {
  const { m, v, dark, hover } = p
  const uid = useId().replace(/[^a-zA-Z0-9]/g, '')
  const ref = useRef<SVGSVGElement>(null)
  const drag = useRef<{ start: Pair; pole?: number; max: number; weights?: Pair } | null>(null)
  const [selection, setSelection] = useState<{ x: Pair; y: Pair }>()
  const [pan, setPan] = useState<{
    start: Pair
    left: number
    right: number
    x: Pair
    y: Pair
    previousX?: Pair
    previousY?: Pair
  }>()
  const mode = p.zoomAxes?.[c] ?? 'x'
  const a = appearance,
    size = a.fontSize
  const isPlane = c === 'plane',
    field = v.plane
  const image = useMemo(() => (isPlane && field ? colorPlane(field) : ''), [isPlane, field])
  const plot = view ?? plotView(c, p, domain)
  const { ss, weights, lines, xd, yd } = plot
  const palette = a.mono ? colors.map(() => (dark ? 'white' : '#1f252a')) : dark ? darkColors : colors
  const fg = dark ? '#b4c6cc' : '#62717a',
    axis = dark ? '#425457' : '#d6dfdf',
    bg = dark ? '#17272a' : 'white'
  const top = paper ? size * 2.35 : 9,
    bot = height - size * (paper ? 3.5 : 2.35)
  const h = bot - top
  const yt = ticks(yd, Math.min(6, Math.max(3, Math.floor(h / (size * 2.5)))))
  const labelWidth = (values: number[]) => Math.max(0, ...values.map((x) => tickLabel(x).length)) * 0.61
  // Keep the scale fixed under the pointer even if new tick labels are wider.
  const l = pan?.left ?? Math.min(width * 0.36, size * Math.max(paper ? 4.7 : 3.85, 0.85 + labelWidth(yt)))
  const right = paper ? 1.45 : isPlane || c === 'resolution' ? 4.6 : c === 'iw' || c === 'tail' ? 2.9 : 2.2
  const ticksAcross = (w: number, spacing: number) =>
    ticks(xd, Math.min(10, Math.floor(w / (size * spacing))))
  const labels = labelWidth(ticksAcross(width - size * right - l, 4.3))
  const r = pan?.right ?? width - size * (right + Math.max(0, labels - 2.5) * 0.5)
  const w = r - l
  const xt = ticksAcross(w, Math.max(4.3, labels + 0.9))
  const X = (x: number) => l + (w * (x - xd[0])) / (xd[1] - xd[0]),
    Y = (y: number) => bot - (h * (y - yd[0])) / (yd[1] - yd[0])
  const xLab = chartInfo[c][2],
    tickColor = isPlane ? '#ffffffba' : axis
  const xLabel = paper ? xLab + (sameEnergy(c) || c === 'iw' || c === 'tail' ? ` [${m.unit}]` : '') : xLab
  const path = (s: Series, fill = false) => {
    let d = '',
      pen = false,
      previous = 0
    const close = () => {
      if (pen && fill) d += `L${X(previous)} ${Y(0)}Z`
      pen = false
    }
    for (const [x, y] of s.points) {
      if (!Number.isFinite(y)) {
        close()
        continue
      }
      if (fill && !pen) {
        d += `M${X(x)} ${Y(0)}`
        pen = true
      }
      d += (pen ? 'L' : 'M') + X(x).toFixed(2) + ' ' + Y(y).toFixed(2)
      pen = true
      previous = x
    }
    close()
    return d
  }
  const target: Target | undefined =
    c === 'density' && m.mode === 'raw'
      ? 'raw'
      : c === 'sigma' && !m.iterations
        ? 'sigma'
        : c === 'delta' && m.mode === 'impurity'
          ? 'delta'
          : c === 'dos' && m.lattice === 'Custom' && !m.equalVariance
            ? 'dos'
            : undefined
  const poleMax = Math.max(0.001, ...lines.map((t) => Math.abs(t[1])))
  const poleY = (a: number) => (weights ? Y(a) : top + h * (0.97 - (0.85 * Math.abs(a)) / poleMax))
  const outsideRaster =
    isPlane &&
    field &&
    hover?.chart === c &&
    (hover.x < field.domain[0] ||
      hover.x > field.domain[1] ||
      hover.y < field.imagDomain[0] ||
      hover.y > field.imagDomain[1])
  const activeHover =
    !outsideRaster && hover && (hover.chart === c || (sameEnergy(c) && sameEnergy(hover.chart)))
      ? hover
      : undefined
  function pointer(e: PointerEvent) {
    const rect = ref.current!.getBoundingClientRect()
    const px = e.clientX - rect.left,
      py = e.clientY - rect.top
    const x = xd[0] + (xd[1] - xd[0]) * clamp((px - l) / w, 0, 1)
    const y = yd[1] - (yd[1] - yd[0]) * clamp((py - top) / h, 0, 1)
    return { x, y, px, py }
  }
  function onDown(e: PointerEvent) {
    if (paper || !p.setHover || e.button !== 0 || !e.isPrimary) return
    ref.current?.setPointerCapture(e.pointerId)
    if (e.shiftKey) {
      e.preventDefault()
      p.setHover()
      setPan({
        start: [e.clientX, e.clientY],
        left: l,
        right: r,
        x: xd,
        y: yd,
        previousX: p.zoom[c],
        previousY: p.zoomY?.[c],
      })
      return
    }
    const { x, y } = pointer(e)
    const pole = (e.target as SVGElement).getAttribute('data-pole')
    drag.current = {
      start: [x, y],
      pole: pole === null ? undefined : +pole,
      max: poleMax * (target === 'dos' ? (v.dosMass ?? 1) : 1),
      weights: weights ? yd : undefined,
    }
  }
  function onMove(e: PointerEvent) {
    if (paper || !p.setHover || !e.isPrimary) return
    if (pan) {
      // Start from the original ranges on every frame. Ignore a few pixels of
      // cross-axis motion so an intended horizontal pan preserves Auto Y.
      const dx = pan.start[0] - e.clientX
      const dy = e.clientY - pan.start[1]
      const x =
        Math.abs(dx) < 4
          ? pan.previousX
          : (panDomain(pan.x, (dx * (pan.x[1] - pan.x[0])) / w, limits(c, m)) ?? pan.previousX)
      const y =
        Math.abs(dy) < 4
          ? pan.previousY
          : (panDomain(pan.y, (dy * (pan.y[1] - pan.y[0])) / h) ?? pan.previousY)
      if (x !== p.zoom[c] || y !== p.zoomY?.[c]) p.setZoom?.(c, x, y)
      return
    }
    const { x, y, px, py } = pointer(e),
      d = drag.current
    if (d) {
      if (d.pole !== undefined && target) {
        const weight = d.weights
          ? Math.abs(d.weights[1] - ((py - top) / h) * (d.weights[1] - d.weights[0]))
          : clamp((0.97 - (py - top) / h) / 0.85, 0.001, 1.3) * d.max
        p.drag?.(target, d.pole, +x.toPrecision(7), +weight.toPrecision(7))
      } else setSelection({ x: mode === 'y' ? xd : [d.start[0], x], y: mode === 'x' ? yd : [d.start[1], y] })
    }
    const snap = (c === 'iw' || c === 'tail') && ss[0]?.points.length ? closest(ss[0].points, x)[0] : x
    p.setHover({ chart: c, x: snap, y, pos: [px, py] })
  }
  function onUp(e: PointerEvent) {
    if (!e.isPrimary) return
    if (pan) {
      setPan(undefined)
      return
    }
    const d = drag.current
    if (d && d.pole === undefined) {
      const { x, y } = pointer(e)
      const [x0, y0] = d.start
      const changeX = mode !== 'y' && Math.abs(X(x0) - X(x)) > 8
      const changeY = mode !== 'x' && Math.abs(Y(y0) - Y(y)) > 8
      if (changeX || changeY)
        p.setZoom?.(
          c,
          changeX ? [Math.min(x0, x), Math.max(x0, x)] : p.zoom[c],
          changeY ? [Math.min(y0, y), Math.max(y0, y)] : p.zoomY?.[c],
        )
    }
    drag.current = null
    setSelection(undefined)
  }
  const hx = activeHover?.x ?? 0
  const picked =
    activeHover && isPlane && field
      ? domainValue(
          field,
          (hx - field.domain[0]) / (field.domain[1] - field.domain[0]),
          (field.imagDomain[1] - activeHover.y) / (field.imagDomain[1] - field.imagDomain[0]),
        )
      : undefined
  const kernelHover = hover && ['tau', 'iw', 'real'].includes(hover.chart) && c === 'density' ? hover : null
  const kp = kernelHover
    ? ss[0].points.map(
        ([x]) => [x, kernel(x, kernelHover.chart as 'real' | 'iw' | 'tau', kernelHover.x, m)] as Pair,
      )
    : []
  const kh = Math.max(0.00001, ...kp.map((t) => (Number.isFinite(t[1]) ? Math.abs(t[1]) : 0)))
  const indices = target
    ? m[target].flatMap((t, i) => (t.off || t.kind !== 'Pole' ? [] : t.mirror ? [i, i] : [i]))
    : []
  const nearby = lines.find(([x, w]) => w && Math.abs(X(x) - X(hx)) < 7)
  const legendWidths = ss.map((s) => size * (2.5 + 0.54 * s.label.length))
  const legendWidth = legendWidths.reduce((a, b) => a + b, 0)
  const title =
    (letter ?? '') +
    ' ' +
    (a.labels
      ? isPlane
        ? p.plane + '(z)'
        : c === 'resolution' && ss.length > 1
          ? 'Resolution'
          : chartInfo[c][1]
      : '')
  const legendScale = Math.min(1, Math.max(1, w - title.length * size * 0.65) / legendWidth)
  return (
    <svg
      ref={ref}
      viewBox={`0 0 ${width} ${height}`}
      width={width}
      height={height}
      role="img"
      aria-label={chartInfo[c][0]}
      className={paper ? 'publication' : 'graph'}
      data-panning={pan ? true : undefined}
      style={!paper && mode !== 'x' ? { touchAction: 'none' } : undefined}
      fontSize={size}
      fontFamily={paper ? 'PlotFont, sans-serif' : 'IBM Plex Mono, PlotFont, monospace'}
      fill={fg}
      onPointerDown={onDown}
      onPointerMove={onMove}
      onPointerUp={onUp}
      onLostPointerCapture={(e) => {
        if (e.target !== e.currentTarget) return
        setPan(undefined)
        drag.current = null
        setSelection(undefined)
      }}
      onPointerLeave={() => p.setHover?.()}
      onDoubleClick={(e) => !paper && !e.shiftKey && p.setZoom?.(c)}
    >
      <defs>
        <clipPath id={'clip' + uid}>
          <rect x={l - 1} width={w + 2} y={top - 1} height={h + 2} rx={isPlane && !paper ? 6 : 0} />
        </clipPath>
        <linearGradient id={'fill' + uid} x1="0" x2="0" y1="0" y2="1">
          <stop offset="0%" stopColor={palette[0]} stopOpacity=".24" />
          <stop offset="100%" stopColor={palette[0]} stopOpacity=".025" />
        </linearGradient>
      </defs>
      {paper && !a.transparent && <rect width={width} height={height} fill={bg} />}
      {paper && (
        <text x={l} y={size * 1.45} fill={fg} fontSize={size * 1.1}>
          {title}
        </text>
      )}
      {paper &&
        a.legend &&
        ss.length > 1 &&
        ss.map((s, i) => (
          <g
            key={i}
            transform={`translate(${r - legendWidths.slice(i).reduce((a, b) => a + b, 0) * legendScale},${size * 1.15}) scale(${legendScale})`}
          >
            <line
              x2={size * 1.4}
              stroke={palette[s.color]}
              strokeWidth={a.stroke}
              strokeDasharray={s.dash || (a.mono && i > 0) ? '3 2' : undefined}
            />
            <text x={size * 1.65} y={size * 0.32} fontSize={size * 0.82}>
              {s.label}
            </text>
          </g>
        ))}
      {/* Keep the last raster aligned to its original coordinates during a live resize. */}
      {image && field && (
        <image
          href={image}
          x={X(field.domain[0])}
          width={X(field.domain[1]) - X(field.domain[0])}
          y={Y(field.imagDomain[1])}
          height={Y(field.imagDomain[0]) - Y(field.imagDomain[1])}
          preserveAspectRatio="none"
          clipPath={`url(#clip${uid})`}
        />
      )}
      {paper && <path d={`M${l} ${top}V${bot}H${r}`} fill="none" stroke={fg} strokeWidth=".55" />}
      {xt.map((x) => (
        <g key={x}>
          {a.grid && (
            <line
              x1={X(x)}
              x2={X(x)}
              y1={top}
              y2={bot}
              stroke={tickColor}
              opacity={isPlane ? 0.27 : 0.65}
              strokeDasharray="3 4"
            />
          )}
          <line x1={X(x)} x2={X(x)} y1={bot} y2={bot + (a.inward ? -3 : 3)} stroke={axis} />
          <text x={X(x)} y={bot + size * 1.55} textAnchor="middle">
            {tickLabel(x)}
          </text>
        </g>
      ))}
      {yt.map((y) => (
        <g key={y}>
          {(a.grid || y === 0) && (
            <line
              y1={Y(y)}
              y2={Y(y)}
              x1={l}
              x2={r}
              opacity={y === 0 ? 0.95 : isPlane ? 0.27 : 0.7}
              stroke={tickColor}
              strokeDasharray={y === 0 ? undefined : '3 4'}
            />
          )}
          {a.inward && <line x1={l} x2={l + 3} y1={Y(y)} y2={Y(y)} stroke={fg} />}
          <text y={Y(y) + size * 0.33} x={l - size * 0.75} textAnchor="end">
            {tickLabel(y)}
          </text>
        </g>
      ))}
      {a.labels && (
        <text
          x={paper ? (l + r) / 2 : width - 1}
          y={paper ? height - size * 0.38 : bot + size * 1.58}
          textAnchor={paper ? 'middle' : 'end'}
          fontFamily={paper ? 'PlotFont' : 'Georgia,PlotFont,serif'}
          fontSize={size * 1.18}
          fontStyle={paper ? 'normal' : 'italic'}
        >
          {xLabel}
        </text>
      )}
      {isPlane && a.labels && (
        <text x={l + 6} y={top + 14} fill="white">
          Im z
        </text>
      )}
      <g clipPath={`url(#clip${uid})`}>
        {ss.map((s, i) => {
          const stroke = palette[s.color],
            d = path(s)
          const dashed = s.dash || (a.mono && i > 0)
          return (
            <g key={i}>
              {s.fill && d && (
                <path
                  d={path(s, true)}
                  fill={paper ? stroke : `url(#fill${uid})`}
                  fillOpacity={paper ? 0.08 : 1}
                />
              )}
              <path
                d={d}
                fill="none"
                stroke={stroke}
                strokeWidth={a.stroke * (s.dots ? 0.72 : 1)}
                strokeDasharray={dashed ? '5 3' : undefined}
                strokeLinejoin="round"
                strokeLinecap="round"
              />
              {s.dots &&
                s.points.length < 600 &&
                s.points.map(
                  ([x, y], j) =>
                    Number.isFinite(y) && (
                      <circle
                        key={j}
                        cx={X(x)}
                        cy={Y(y)}
                        r={s.points.length > 70 ? 1.6 : 2.85}
                        fill={stroke}
                        stroke={bg}
                        strokeWidth=".8"
                      />
                    ),
                )}
            </g>
          )
        })}
        {kernelHover && (
          <g>
            <path
              d={kp
                .map(([x, y], i) =>
                  Number.isFinite(y)
                    ? `${i && Number.isFinite(kp[i - 1][1]) ? 'L' : 'M'}${X(x)} ${top + h * (0.5 - (0.44 * y) / kh)}`
                    : '',
                )
                .join('')}
              stroke={palette[2]}
              strokeWidth="1.8"
              strokeDasharray="5 3"
              fill="none"
            />
            <text x={r - 5} y={top + 13} textAnchor="end" fill={palette[2]}>
              scaled {kernelHover.chart === 'real' ? 'Re' : '−'} kernel
            </text>
          </g>
        )}
        {lines.map(([x, weight], i) => {
          if (weight === 0) return null
          const editable = !paper && target && m[target][indices[i]] && !m[target][indices[i]].mirror
          const clr = weight < 0 ? '#d84639' : palette[[0, 2, 1, 3, 4, 5][(indices[i] ?? i) % 6]]
          return (
            <g key={i}>
              <line
                x1={X(x)}
                x2={X(x)}
                y1={Y(0)}
                y2={poleY(weight)}
                stroke={clr}
                strokeWidth={a.stroke * 0.95}
                strokeDasharray="4 2"
              />
              <circle
                data-pole={editable ? indices[i] : undefined}
                style={{ cursor: editable ? 'grab' : 'auto' }}
                cx={X(x)}
                cy={poleY(weight)}
                r={paper ? 3.2 : 5.7}
                fill={clr}
                stroke={bg}
                strokeWidth="1.6"
              >
                <title>{`E = ${fmt(x)}, W = ${fmt(weight)}${editable ? ' · drag to edit' : ''}`}</title>
              </circle>
            </g>
          )
        })}
        {isPlane && (
          <g>
            <line
              x1={l}
              x2={r}
              y1={Y(m.eta)}
              y2={Y(m.eta)}
              stroke="white"
              opacity=".72"
              strokeDasharray="4 4"
            />
            {(v.extended.iw ?? v.fields.iw)
              .flatMap(([x]) => [x, -x])
              .filter((x) => x >= yd[0] && x <= yd[1])
              .map((x) => (
                <circle
                  key={x}
                  cx={X(0)}
                  cy={Y(x)}
                  r={hover?.chart === 'iw' && Math.abs(x) === hover.x ? 5 : 2.45}
                  fill="white"
                  stroke="#1b364c"
                  strokeWidth=".7"
                />
              ))}
            {(p.plane === 'G' || p.plane === '1/G') && (
              <>
                {v.poles.map(
                  ([x, w], i) =>
                    w !== 0 && (
                      <circle
                        key={i}
                        cx={X(x)}
                        cy={Y(0)}
                        r="4.25"
                        fill={p.plane === 'G' ? '#17262d' : 'white'}
                        stroke="white"
                        strokeWidth="1.6"
                      />
                    ),
                )}
                {v.zeros.map((x, i) => (
                  <circle
                    key={i}
                    cx={X(x)}
                    cy={Y(0)}
                    r="4"
                    fill={p.plane === 'G' ? 'white' : '#17262d'}
                    stroke="#17262d"
                    strokeWidth="1.4"
                  />
                ))}
              </>
            )}
          </g>
        )}
        {selection && (
          <rect
            x={X(Math.min(...selection.x))}
            y={Y(Math.max(...selection.y))}
            height={Math.abs(Y(selection.y[0]) - Y(selection.y[1]))}
            width={Math.abs(X(selection.x[0]) - X(selection.x[1]))}
            fill="#06917c"
            fillOpacity=".15"
            stroke="#06917c"
            strokeWidth="1"
          />
        )}
        {activeHover && (
          <g pointerEvents="none">
            <line
              x1={X(hx)}
              x2={X(hx)}
              y1={top}
              y2={bot}
              stroke={isPlane ? 'white' : fg}
              strokeDasharray="4 3"
            />
            {ss.map((s, i) => {
              if (!s.points.length) return null
              const [x, y] = closest(s.points, hx)
              return (
                Number.isFinite(y) && (
                  <circle key={i} cx={X(x)} cy={Y(y)} r="3.5" stroke={bg} fill={palette[s.color]} />
                )
              )
            })}
          </g>
        )}
      </g>
      {!paper && (
        <>
          <ScaleBar
            axis="x"
            c={c}
            p={p}
            domain={xd}
            from={l}
            to={r}
            box={{ x: 0, y: bot, width, height: height - bot }}
          />
          <ScaleBar
            axis="y"
            c={c}
            p={p}
            domain={yd}
            from={bot}
            to={top}
            box={{ x: 0, y: 0, width: l, height: bot }}
          />
        </>
      )}
      {activeHover?.chart === c && !selection && (
        <g pointerEvents="none" transform={`translate(${X(hx) > width * 0.52 ? l + 6 : r - 162},${top + 3})`}>
          <rect
            width="156"
            height={picked ? 71 : (nearby ? 41 : 25) + Math.min(5, ss.length) * 16}
            rx="6"
            fill="#13282e"
            opacity=".94"
          />
          <text fill="white" x={9} y={16}>
            {picked
              ? `z ≈ ${fmt(hx)} ${activeHover.y < 0 ? '−' : '+'} ${fmt(Math.abs(activeHover.y))}i`
              : `${xLab} ${fmt(hx, 5)}`}
          </text>
          {(picked
            ? [
                `Re ${fmt(picked[0], 6)}`,
                `Im ${fmt(picked[1], 6)}`,
                `arg ${fmt(Math.atan2(picked[1], picked[0]) / Math.PI)}π`,
              ]
            : ss
                .slice(0, 5)
                .map((s) => `${s.label}   ${s.points.length ? fmt(closest(s.points, hx)[1], 6) : '—'}`)
          ).map((s, i) => (
            <text key={i} x={9} y={32 + i * 16} fill={picked ? 'white' : darkColors[ss[i].color]}>
              {s}
            </text>
          ))}
          {nearby && (
            <text x={9} y={32 + Math.min(5, ss.length) * 16} fill="white">
              Residue {fmt(nearby[1], 6)}
            </text>
          )}
        </g>
      )}
    </svg>
  )
}

export function Plot({ c, p }: { c: Chart; p: Plots }) {
  const box = useRef<HTMLDivElement>(null)
  const [size, setSize] = useState<Pair>([450, 180])
  useEffect(() => {
    const observer = new ResizeObserver(([e]) => setSize([e.contentRect.width, e.contentRect.height]))
    observer.observe(box.current!)
    return () => observer.disconnect()
  }, [])
  const view = useMemo(
    () => plotView(c, p),
    [
      c,
      p.m,
      p.v,
      p.snaps,
      p.kernel?.kind,
      p.kernel?.point,
      p.showPartial,
      p.tailCorrect,
      p.showBare,
      p.damped,
      p.zoom[c],
      p.zoomY?.[c],
    ],
  )
  const { ss, xd, yd, autoX, autoY } = view
  const mode = p.zoomAxes?.[c] ?? 'x'
  const fitY = !p.zoomY?.[c]
  const zoomed = p.zoom[c] || !fitY
  const nextX = mode !== 'y' ? widerDomain(xd, limits(c, p.m)) : undefined
  const nextY = mode !== 'x' ? widerDomain(yd) : undefined
  return (
    <section className={'plot ' + c + (zoomed ? ' zoomed' : '')} data-chart={c}>
      <header>
        <h3>
          <Term info={chartDefinition(c, p)}>
            {chartInfo[c][0]}
            {c !== 'plane' && <i className="formula"> {chartInfo[c][1]}</i>}
          </Term>
        </h3>
        {c === 'plane' && (
          <select
            className="plane-select"
            value={p.plane}
            onChange={(e) => p.selectPlane?.(e.target.value as Plane)}
            aria-label="Complex function"
          >
            {(p.m.mode === 'raw' ? ['G', '1/G'] : ['G', '1/G', 'Σ', 'Δ']).map((x) => (
              <option key={x} value={x}>
                {x}(z)
              </option>
            ))}
          </select>
        )}
        <div className="spacer" />
        {c === 'plane' ? (
          <div className="phase-key">
            −π <i style={{ background: phaseGradient }} /> π
          </div>
        ) : ss.length > 1 ? (
          <Legend series={ss} dark={p.dark} />
        ) : c === 'density' && p.v.poles.length > 0 ? (
          <span
            className="pole-key"
            title="Hover over a marker to read its integrated residue. With a continuum, stems use a separate relative scale."
          >
            <i /> Pole weights
          </span>
        ) : null}
        {zoomed && (
          <button className="icon" title="Reset zoom" onClick={() => p.setZoom?.(c)}>
            <RotateCcw />
          </button>
        )}
        <label
          className="auto-y"
          title={
            c === 'plane'
              ? 'Auto-rescale Im z with the model’s energy range. Turn off to hold the current limits.'
              : 'Auto-rescale Y to visible data. Turn off to hold the current limits.'
          }
        >
          <input
            type="checkbox"
            role="switch"
            checked={fitY}
            onChange={(e) => p.setZoom?.(c, p.zoom[c], e.target.checked ? undefined : yd)}
          />
          Auto Y
        </label>
        <div className="zoom-tools">
          <button
            className="axis-button"
            title="Axis settings"
            aria-label="Axis settings"
            aria-haspopup="dialog"
            onClick={() => p.configure?.({ c, autoX, autoY })}
          >
            {mode.toUpperCase()}
            <ChevronDown />
          </button>
          <button
            className="icon zoom-out"
            title="Zoom out"
            disabled={!nextX && !nextY}
            onClick={() => p.setZoom?.(c, nextX ?? p.zoom[c], nextY ?? p.zoomY?.[c])}
          >
            <ZoomOut />
          </button>
        </div>
        <button
          className="icon plot-export"
          title={`Export ${chartInfo[c][0]}`}
          onClick={() => p.exportChart?.(c)}
        >
          <Download />
        </button>
        <button
          className="icon"
          title={p.expanded ? 'Close enlarged chart' : 'Enlarge ' + chartInfo[c][0]}
          onClick={() => p.expand?.(p.expanded ? undefined : c)}
        >
          {p.expanded ? <Minimize2 /> : <Maximize2 />}
        </button>
      </header>
      <div ref={box} className="plot-area">
        {size[0] > 100 && size[1] > 75 && <Graph p={p} c={c} width={size[0]} height={size[1]} view={view} />}
      </div>
    </section>
  )
}
