import { useEffect, useRef, useState, type ReactNode } from 'react'
import {
  ChevronDown,
  ChevronRight,
  Copy,
  Eye,
  EyeOff,
  FlaskConical,
  FlipHorizontal2,
  Plus,
  Trash2,
  X,
  Pause,
  Play,
  SkipForward,
  RotateCcw,
  PanelLeftClose,
} from 'lucide-react'
import { type Result } from './engine'
import {
  type Model,
  type Part,
  type Target,
  type Lattice,
  part,
  shapes,
  fmt,
  clamp,
  targetNames,
  latticeNames,
  pole,
} from './model'
import { table } from './presets'
import { checkGrid, rows } from './exchange'
import { colors } from './plots'
import { Term, parameterInfo } from './definitions'

export type Edit = (mod: Partial<Model>, merge?: string) => void
export function NumberBox({
  value,
  label,
  change,
  min = -1e5,
  max = 1e5,
  step = 0.01,
}: {
  value: number
  label: string
  change: (n: number) => void
  min?: number
  max?: number
  step?: number
}) {
  const [text, set] = useState<string>()
  return (
    <input
      className="number"
      aria-label={label}
      type="number"
      min={min}
      max={max}
      step={step}
      value={text ?? fmt(value, 8)}
      onFocus={(e) => e.target.select()}
      onChange={(e) => {
        set(e.target.value)
        const n = e.target.valueAsNumber
        if (Number.isFinite(n) && n >= min && n <= max && (step !== 1 || Number.isInteger(n))) change(n)
      }}
      onBlur={() => set(undefined)}
      onKeyDown={(e) => {
        if (e.key === 'Enter') e.currentTarget.blur()
      }}
    />
  )
}
export function Slider({
  label,
  sym,
  value,
  min,
  max,
  step = 0.01,
  change,
  log = false,
}: {
  label: string
  sym?: string
  value: number
  min: number
  max: number
  step?: number
  change: (x: number) => void
  log?: boolean
}) {
  // Give zero its own stop on the logarithmic broadening control.
  const floor = log && min === 0 ? Math.log(0.001) - 0.4 : 0
  const fn = log ? (n: number) => (n === 0 ? floor : Math.log(n)) : (n: number) => n
  const pos = clamp(((fn(value) - fn(min)) / (fn(max) - fn(min))) * 100, 0, 100)
  return (
    <div className="slider">
      <label>
        <Term info={parameterInfo[label]}>
          {sym && <i>{sym}</i>}
          {label}
        </Term>
      </label>
      <input
        type="range"
        min={fn(min)}
        max={fn(max)}
        step={log ? 0.001 : step}
        value={fn(value)}
        aria-label={label + ' slider'}
        aria-valuetext={log && value === 0 ? '0⁺ (retarded limit)' : fmt(value, 6)}
        style={{ background: `linear-gradient(to right, var(--accent) ${pos}%, var(--track) ${pos}%)` }}
        onChange={(e) => {
          const x = e.target.valueAsNumber
          change(log ? (min === 0 && x <= floor ? 0 : +Math.exp(x).toPrecision(3)) : x)
        }}
      />
      <NumberBox label={label} {...{ value, min, max, step, change }} />
    </div>
  )
}
export function Modal({
  title,
  children,
  close,
  wide = false,
}: {
  title: string
  children: ReactNode
  close: () => void
  wide?: boolean
}) {
  useEffect(() => {
    const key = (e: KeyboardEvent) => {
      if (e.key === 'Escape') {
        e.stopPropagation()
        close()
      }
    }
    window.addEventListener('keydown', key)
    return () => window.removeEventListener('keydown', key)
  }, [close])
  return (
    <div
      className="veil"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget) close()
      }}
    >
      <div role="dialog" aria-modal="true" aria-label={title} className={'modal' + (wide ? ' wide' : '')}>
        <header>
          <h2>{title}</h2>
          <button className="icon" aria-label="Close dialog" onClick={close}>
            <X />
          </button>
        </header>
        {children}
      </div>
    </div>
  )
}
function KnotPlot({
  data,
  setData,
  signed,
}: {
  data: number[][]
  setData: (data: number[][]) => void
  signed: boolean
}) {
  const active = useRef<{ index: number; bounds: number[] } | null>(null)
  const bounds = () => {
    const min = data[0][0],
      max = data.at(-1)![0],
      dx = max - min
    const low = Math.min(0, ...data.map((r) => r[1])),
      high = Math.max(0, ...data.map((r) => r[1])),
      dy = high - low || 1
    return [min - 0.06 * dx, max + 0.06 * dx, low - 0.14 * dy, high + 0.2 * dy]
  }
  const [a, b, c, d] = active.current?.bounds ?? bounds()
  const x = (t: number) => (420 * (t - a)) / (b - a),
    y = (t: number) => (150 * (d - t)) / (d - c)
  return (
    <svg
      className="knot-plot"
      viewBox="0 0 420 150"
      aria-label="Drag to edit the finite prefactor"
      onPointerDown={(e) => {
        const marker = (e.target as SVGElement).getAttribute('data-knot')
        if (marker === null) return
        active.current = { index: +marker, bounds: bounds() }
        e.currentTarget.setPointerCapture(e.pointerId)
      }}
      onPointerMove={(e) => {
        if (!active.current) return
        const { index: i } = active.current,
          box = e.currentTarget.getBoundingClientRect()
        const u = +(a + ((e.clientX - box.left) * (b - a)) / box.width).toPrecision(8)
        const v = +(d - ((e.clientY - box.top) * (d - c)) / box.height).toPrecision(8)
        if ((i && u <= data[i - 1][0]) || (i < data.length - 1 && u >= data[i + 1][0])) return
        setData(data.map((r, j) => (i === j ? [u, signed ? v : Math.max(0, v)] : r)))
      }}
      onLostPointerCapture={() => {
        active.current = null
        setData(data)
      }}
    >
      <path d={`M0 ${y(0)}H420`} stroke="var(--track)" />
      <polyline
        points={data.map(([u, v]) => `${x(u)},${y(v)}`).join(' ')}
        fill="none"
        stroke="currentColor"
        strokeWidth="2"
      />
      {data.map(([u, v], i) => (
        <circle
          cx={x(u)}
          cy={y(v)}
          key={i}
          data-knot={i}
          r={data.length > 32 ? 3 : 6}
          stroke="var(--paper)"
          fill="currentColor"
        >
          <title>
            {fmt(u, 7)}, {fmt(v, 7)}
          </title>
        </circle>
      ))}
    </svg>
  )
}
function TableEdit({
  c,
  change,
  close,
  signed,
}: {
  c: Part
  change: (p: Partial<Part>) => void
  close: () => void
  signed: boolean
}) {
  const [value, setValue] = useState(
    table(c)
      .map((row) => row.join(' '))
      .join('\n'),
  )
  const [err, setErr] = useState('')
  let data: number[][] = []
  try {
    const parsed = rows(value)
    checkGrid(parsed)
    if (parsed.length >= 2 && parsed.length <= 100 && parsed[0].length === 2) data = parsed
  } catch {
    /* Validate the full table on Apply. */
  }
  return (
    <Modal title="Continuum knots" close={close}>
      <p>Two columns: energy and finite prefactor. The edge factors are applied after interpolation.</p>
      {data.length > 0 && (
        <>
          <KnotPlot
            data={data}
            signed={signed}
            setData={(rs) => setValue(rs.map((r) => r.join(' ')).join('\n'))}
          />
          <p>Drag a knot or edit the table. The guide connects knots with straight lines.</p>
        </>
      )}
      <textarea
        aria-label="Prefactor knots"
        rows={data.length ? 6 : 12}
        value={value}
        onChange={(e) => setValue(e.target.value)}
      />
      {err && <p className="err">{err}</p>}
      <button
        className="primary"
        onClick={() => {
          try {
            const xy = rows(value)
            checkGrid(xy)
            if (xy.length < 2 || xy[0].length !== 2)
              throw new Error('Provide at least two rows of two numbers.')
            if (!signed && xy.some((r) => r[1] < 0))
              throw new Error('Enable unrestricted editing to use negative values.')
            const old = table(c)
            const window =
              c.window && (old[0][0] !== c.window[0] || old.at(-1)![0] !== c.window[1]) ? c.window : undefined
            if (window && (window[0] < xy[0][0] || window[1] > xy.at(-1)![0]))
              throw new Error('The knots must cover the imported window.')
            change({ xy, source: undefined, window })
            close()
          } catch (e) {
            setErr((e as Error).message)
          }
        }}
      >
        Apply table
      </button>
    </Modal>
  )
}
function ComponentEditor({
  c,
  index,
  update,
  remove,
  clone,
  unrestricted,
}: {
  c: Part
  index: number
  update: (p: Partial<Part>, key?: string) => void
  remove: () => void
  clone: () => void
  unrestricted: boolean
}) {
  const [details, setDetails] = useState(false),
    [tableOpen, setTable] = useState(false)
  const color = colors[[0, 2, 1, 3, 4, 5][index % 6]]
  const isPole = c.kind === 'Pole',
    custom = c.kind === 'Custom'
  function number(
    key: 'e' | 'd' | 'w' | 'p' | 'q' | 'l' | 'r' | 'gap',
    label: string,
    min?: number,
    max?: number,
    step?: number,
  ) {
    return (
      <label>
        <Term info={parameterInfo[label]}>{label}</Term>
        <NumberBox
          label={`${label} ${index + 1}`}
          value={c[key]}
          min={min}
          max={max}
          step={step}
          change={(n) => update({ [key]: n }, key)}
        />
      </label>
    )
  }
  return (
    <article
      className={'component' + (c.off ? ' disabled' : '')}
      style={{ '--component': color } as React.CSSProperties}
    >
      <header>
        <span className="component-symbol">
          {isPole ? (
            <svg width="20" height="20" viewBox="0 0 20 20">
              <path stroke="currentColor" strokeWidth="1.7" d="M3 16h14M10 16V4" />
              <circle fill="currentColor" cx="10" cy="5" r="3" />
            </svg>
          ) : (
            <svg width="22" height="22" viewBox="0 0 22 22">
              <path
                d="M2 17C8 17 6 5 11 5S14 17 20 17Z"
                fill="currentColor"
                fillOpacity=".18"
                stroke="currentColor"
                strokeWidth="1.6"
              />
            </svg>
          )}
        </span>
        <button className="plain grow part-name" onClick={() => setDetails(!details)}>
          {c.name ?? (isPole ? 'Delta peak' : c.kind)} <small>{index + 1}</small>
          {details ? <ChevronDown /> : <ChevronRight />}
        </button>
        <button
          className="icon"
          title={c.off ? 'Enable component' : 'Disable component'}
          onClick={() => update({ off: !c.off })}
        >
          {c.off ? <EyeOff /> : <Eye />}
        </button>
        <button className="icon" title="Remove component" onClick={remove}>
          <Trash2 />
        </button>
      </header>
      <div className="numbers">
        {number('e', custom ? 'Shift' : isPole ? 'Energy' : 'Center')}
        {number('w', custom ? 'Scale' : 'Weight', unrestricted ? -1e4 : 0)}
        {!isPole &&
          !custom &&
          number('d', c.kind === 'Gaussian' ? 'σ' : c.kind === 'Lorentzian' ? 'HWHM' : 'Half-width', 0.0001)}
        {c.kind === 'BCS' && number('gap', 'Gap', 0.0001)}
        {c.kind === 'Pseudogap' && number('p', 'Power r', -0.99, 16)}
        {(c.kind === 'Power law' || (custom && details)) && (
          <>
            {number('p', 'Power L', -1, 16)}
            {number('q', 'Power R', -1, 16)}
            {number('l', 'Log L', -2, 2, 1)}
            {number('r', 'Log R', -2, 2, 1)}
          </>
        )}
      </div>
      {custom && (
        <button className="text-button knots" onClick={() => setTable(true)}>
          Edit {table(c).length} knots
        </button>
      )}
      {tableOpen && <TableEdit c={c} change={update} close={() => setTable(false)} signed={unrestricted} />}
      {details && (
        <div className="part-actions">
          <button title="Duplicate" onClick={clone}>
            <Copy /> Copy
          </button>
          <button
            title="Add a reflected copy"
            aria-pressed={!!c.mirror}
            onClick={() => update({ mirror: !c.mirror })}
          >
            <FlipHorizontal2 /> Pair ±
          </button>
          {custom && (
            <select
              aria-label="Interpolation"
              value={c.interpolation ?? 'linear'}
              onChange={(e) => update({ interpolation: e.target.value as Part['interpolation'] })}
            >
              <option>linear</option>
              <option>steffen</option>
            </select>
          )}
        </div>
      )}
      {c.kind === 'Lorentzian' && <small>Truncated at ±100 HWHM and normalized.</small>}
      {c.kind === 'Gaussian' && <small>Truncated at ±7σ and normalized.</small>}
      {c.mirror && (
        <small>Reflected pair · {custom ? 'same scale on both sides' : 'total weight split equally'}</small>
      )}
    </article>
  )
}
const geom: Record<Lattice, string> = {
  Chain: 'M2 14H42',
  Square: 'M7 4H37V24H7ZM22 4V24M7 14H37',
  Cubic: 'M6 9H29V25H6ZM6 9L15 2H38V18L29 25M29 9L38 2',
  Hypercubic: 'M4 23H40M5 23C14 23 14 4 22 4S30 23 39 23',
  Triangular: 'M3 24L13 5L23 24L33 5L43 24ZM13 5H33M8 14H38',
  Bethe: 'M3 2L13 7L3 13M13 7L23 14L13 21L3 17M13 21L3 26M23 14L33 14L42 6M33 14L42 22',
  Custom: 'M3 24L11 7L16 17L21 5L31 16L38 10L42 24',
}
function LatticePicker({ m, edit }: { m: Model; edit: Edit }) {
  return (
    <div className="lattice-picker">
      {latticeNames.map((k) => (
        <button key={k} aria-pressed={m.lattice === k} onClick={() => edit({ lattice: k, iterations: 0 })}>
          <svg viewBox="0 0 46 28" width="46" height="28">
            <path d={geom[k]} fill="none" stroke="currentColor" strokeWidth="1.55" strokeLinejoin="round" />
            {k === 'Chain' &&
              [2, 12, 22, 32, 42].map((x) => <circle key={x} cx={x} cy="14" r="2" fill="currentColor" />)}
          </svg>
          {k}
        </button>
      ))}
    </div>
  )
}
export function Solver({ m, v, edit, busy }: { m: Model; v?: Result; edit: Edit; busy: boolean }) {
  const [run, setRun] = useState(false),
    [history, setHistory] = useState<number[]>([])
  const step = () =>
    edit(
      {
        iterations: Math.min(400, m.iterations + 1),
        mu: 0,
        hartree: 0,
        source: undefined,
        name: 'Falicov–Kimball · live',
      },
      'solver',
    )
  const done = !busy && !!m.iterations && !!v && v.residual < 1e-8
  useEffect(() => {
    if (busy) return
    if (!v) {
      setRun(false)
      return
    }
    setHistory((old) => (m.iterations ? [...old.slice(0, m.iterations - 1), v.residual] : []))
    if (done || m.iterations >= 400) {
      setRun(false)
      return
    }
    if (run) {
      const timer = setTimeout(step, 90)
      return () => clearTimeout(timer)
    }
  }, [v, busy, run, m.iterations])
  return (
    <details className="solver">
      <summary>
        <FlaskConical /> Live FK solver
      </summary>
      <p>
        Half-filled Bethe · centered convention. A step sets μ and Σ∞ to zero. Reset returns to the editor
        input.
      </p>
      <Slider
        label="Interaction"
        sym="U"
        value={m.u}
        min={0}
        max={5}
        change={(u) => edit({ u, iterations: 0 }, 'u')}
      />
      <Slider
        label="Mixing"
        value={m.mixing}
        min={0.1}
        max={1}
        change={(mixing) => edit({ mixing, iterations: 0 }, 'mix')}
      />
      <select
        aria-label="Solver seed"
        value={m.seed}
        onChange={(e) => edit({ seed: e.target.value as Model['seed'], iterations: 0 })}
      >
        <option value="current">Editor seed</option>
        <option value="metal">Metallic seed</option>
        <option value="insulator">Insulating seed</option>
      </select>
      <div className="row">
        <button onClick={step} disabled={run || busy || !v || m.iterations >= 400}>
          <SkipForward /> Step
        </button>
        <button className="primary" onClick={() => setRun(!run)} disabled={!v || done || m.iterations >= 400}>
          {run ? (
            <>
              <Pause /> Pause
            </>
          ) : (
            <>
              <Play /> Run
            </>
          )}
        </button>
        <button
          title="Reset solver"
          onClick={() => {
            setRun(false)
            edit({ iterations: 0 })
          }}
        >
          <RotateCcw />
        </button>
      </div>
      {!!m.iterations && (
        <>
          <p>
            Step {m.iterations} ·{' '}
            {busy
              ? 'Computing…'
              : done
                ? 'Matsubara residual below tolerance'
                : `max |δΣ(iωₙ)| = ${fmt(v?.residual ?? NaN, 3)}`}
          </p>
          <svg className="history" viewBox="0 0 240 44">
            <polyline
              points={history
                .map(
                  (h, i) =>
                    `${(i * 236) / Math.max(1, history.length - 1) + 2},${clamp(7 - 4 * Math.log10(h), 2, 42)}`,
                )
                .join(' ')}
              stroke="currentColor"
              strokeWidth={2}
              fill="none"
            />
          </svg>
        </>
      )}
    </details>
  )
}

export function Editor({
  m,
  v,
  edit,
  busy,
  hide,
  freeze,
  openImport,
}: {
  m: Model
  v?: Result
  edit: Edit
  busy: boolean
  hide: () => void
  freeze: () => void
  openImport: (t: Target) => void
}) {
  const [tab, setTab] = useState<Target>('sigma'),
    [adding, setAdding] = useState(false)
  const dm = m.mode === 'dmft'
  const target: Target =
    m.mode === 'raw'
      ? 'raw'
      : dm
        ? tab === 'dos' && m.lattice === 'Custom'
          ? 'dos'
          : 'sigma'
        : tab === 'delta'
          ? 'delta'
          : 'sigma'
  const parts = m[target]
  function setParts(cs: Part[], key?: string) {
    edit({ [target]: cs, iterations: 0, source: undefined }, key)
  }
  function change(index: number, patch: Partial<Part>, key?: string) {
    setParts(
      parts.map((c, i) => (i === index ? { ...c, ...patch } : c)),
      key && target + index + key,
    )
  }
  function param(
    key: 'beta' | 'eta' | 'mu' | 'range' | 'scale' | 'hartree' | 'level' | 'count',
    label: string,
    sym: string,
    min: number,
    max: number,
    step = 0.01,
    log = false,
  ) {
    return (
      <Slider
        label={label}
        sym={sym}
        min={min}
        max={max}
        step={step}
        value={m[key]}
        log={log}
        change={(n) =>
          edit({ [key]: n, ...(['scale', 'hartree', 'mu'].includes(key) ? { iterations: 0 } : {}) }, key)
        }
      />
    )
  }
  return (
    <aside className="editor">
      <div className="editor-top">
        <h2>{dm ? 'Lattice & self-energy' : m.mode === 'raw' ? 'Spectrum editor' : 'Impurity editor'}</h2>
        <button className="icon" title="Collapse editor" onClick={hide}>
          <PanelLeftClose />
        </button>
      </div>
      {dm && (
        <>
          <LatticePicker m={m} edit={edit} />
          {(m.lattice !== 'Custom' || m.equalVariance) &&
            param(
              'scale',
              m.equalVariance || m.lattice === 'Hypercubic' ? 'Std. dev.' : 'Half-width',
              'D',
              0.1,
              8,
            )}
          <label className="check">
            <input
              type="checkbox"
              checked={m.equalVariance}
              onChange={() => edit({ equalVariance: !m.equalVariance, iterations: 0 })}
            />{' '}
            Match second central moment
          </label>
          {m.lattice === 'Bethe' && <Solver {...{ m, v, edit, busy }} />}
          <button className="text-button freeze" disabled={busy || !v} onClick={freeze}>
            Freeze bath → Single impurity
          </button>
        </>
      )}
      {m.mode !== 'raw' && (
        <div className="subtabs">
          <button onClick={() => setTab('sigma')} aria-pressed={target === 'sigma'}>
            Σ Self-energy
          </button>
          {dm ? (
            m.lattice === 'Custom' && (
              <button onClick={() => setTab('dos')} aria-pressed={target === 'dos'}>
                ρ₀ Lattice
              </button>
            )
          ) : (
            <button onClick={() => setTab('delta')} aria-pressed={target === 'delta'}>
              Δ Bath
            </button>
          )}
        </div>
      )}
      {target === 'sigma' && param('hartree', 'Static term', 'Σ∞', -10, 10)}
      {m.mode !== 'raw' &&
        m.sigma.some((c) => !c.off && (c.source === 'metal' || c.source === 'insulator')) && (
          <p className="hint">Hubbard input: Bethe IPT, T = 0. Changing β samples the same spectrum.</p>
        )}
      {m.source === 'share' && m.sigma.length > 0 && (
        <Slider
          label="Interaction share"
          sym="λ"
          value={m.sigma[0].w}
          min={0}
          max={1}
          change={(x) => edit({ sigma: [pole(0, x)], delta: [pole(0, 1 - x)] }, 'share')}
        />
      )}
      {m.source === 'atom' && (
        <Slider
          label="Interaction"
          sym="U"
          value={m.u}
          min={0}
          max={12}
          change={(u) =>
            edit(
              { u, raw: [pole(-u / 2, 0.5), pole(u / 2, 0.5)], range: Math.max(m.range, u * 0.7) },
              'atomU',
            )
          }
        />
      )}
      <div className="section-title">
        Components <span>{parts.length}</span>
        <div className="spacer" />
        <button className="text-button" onClick={() => openImport(target)}>
          Import
        </button>
      </div>
      {m.frozen && (target === 'delta' || target === 'sigma') && m.frozen[target] ? (
        <div className="component row">
          <span className="grow">
            Frozen {m.frozen.input.lattice} {target === 'delta' ? 'Δ' : 'Σ'}
          </span>
          <button
            className="icon"
            title="Remove frozen input"
            onClick={() => {
              const next = { ...m.frozen!, [target]: false }
              edit({ frozen: next.delta || next.sigma ? next : undefined })
            }}
          >
            <Trash2 />
          </button>
        </div>
      ) : (
        parts.length === 0 && <p className="hint">{targetNames[target]} has no dynamic terms.</p>
      )}
      {parts.map((c, i) => (
        <ComponentEditor
          key={i + ':' + c.kind}
          c={c}
          index={i}
          unrestricted={m.unrestricted}
          update={(p, k) => change(i, p, k)}
          remove={() => setParts(parts.filter((_, j) => i !== j))}
          clone={() => setParts([...parts, { ...c }])}
        />
      ))}
      <button className="add" onClick={() => setAdding(true)}>
        <Plus />
        Add component
      </button>
      {adding && (
        <Modal title={'Add to ' + targetNames[target].toLowerCase()} close={() => setAdding(false)}>
          <div className="shapes">
            {shapes.map((kind, i) => (
              <button
                key={kind}
                onClick={() => {
                  setParts([
                    ...parts,
                    part(
                      kind,
                      0,
                      parts.length ? 0.25 : 1,
                      kind === 'Lorentzian' || kind === 'Gaussian' ? 0.2 : 1,
                    ),
                  ])
                  setAdding(false)
                }}
              >
                <svg width={60} height={34} viewBox="0 0 60 34">
                  <path
                    d={
                      [
                        'M3 28H30V4M30 28H57',
                        'M3 28H10V7H50V28H57',
                        'M5 28A25 22 0 0 1 55 28',
                        'M3 28C20 28 20 4 30 4S40 28 57 28',
                        'M3 28Q24 27 27 12Q30 -4 33 12Q36 27 57 28',
                        'M4 4Q6 28 55 28',
                        'M4 5Q25 12 30 28Q35 12 56 5',
                        'M4 28Q27 24 30 3Q33 24 56 28',
                        'M4 5Q11 39 21 5M39 5Q49 39 56 5',
                        'M4 28L14 10L26 19L37 5L55 28',
                      ][i]
                    }
                    fill="none"
                    stroke={colors[i % 4]}
                    strokeWidth="2.3"
                    strokeLinejoin="round"
                  />
                  {i === 0 && <circle cx={30} cy={5} r={3.5} fill={colors[0]} />}
                </svg>
                {kind === 'Pole' ? 'Delta peak' : kind}
              </button>
            ))}
          </div>
          <p>
            Power and log factors apply to the finite prefactor. Split a band at an interior singularity or
            pair a band with its reflection.
          </p>
        </Modal>
      )}
      {(target === 'raw' || target === 'dos') && (
        <button
          className="normalizer text-button"
          onClick={() => {
            const mass = target === 'dos' ? v?.dosMass : v?.moments[0]
            if (mass) setParts(parts.map((c) => (c.off ? c : { ...c, w: c.w / mass })))
          }}
          disabled={busy || !(target === 'dos' ? v?.dosMass : v?.moments[0])}
        >
          Normalize to unit weight
        </button>
      )}
      <section className="parameters">
        <div className="section-title">Parameters</div>
        {param('beta', 'Inverse temp.', 'β', 0.1, 500, 0.5, true)}
        {param('eta', 'Broadening', 'η', 0, 2, 0.005, true)}
        {m.eta === 0 && (
          <p className="boundary-note">η → 0⁺ · Poles are shown as stems. Gaps mark singular values.</p>
        )}
        {m.mode !== 'raw' && param('mu', 'Chemical potential', 'μ', -5, 5)}
        {m.mode === 'impurity' && param('level', 'Level', 'εd', -5, 5)}
        {param('range', 'Energy range', '±', 0.1, 50, 0.1, true)}
        <details>
          <summary>Advanced settings</summary>
          {param('count', 'Frequencies', 'N', 2, 512, 1)}
          <label className="row">
            Energy unit
            <input
              className="unit"
              value={m.unit}
              maxLength={20}
              onChange={(e) => edit({ unit: e.target.value }, 'unit')}
            />
          </label>
          <label className="check">
            <input
              type="checkbox"
              checked={m.unrestricted}
              onChange={() => edit({ unrestricted: !m.unrestricted })}
            />{' '}
            Unrestricted editing
          </label>
          <p>
            Allow signed weights to explore causality violations. Raw energies use the chemical potential as
            zero.
          </p>
        </details>
      </section>
    </aside>
  )
}
