import { createRoot } from 'react-dom/client'
import { Activity, useEffect, useEffectEvent, useLayoutEffect, useRef, useState, lazy, Suspense } from 'react'
import {
  Activity as ActivityIcon,
  ArrowLeft,
  Atom,
  BookOpen,
  Camera,
  ChartNoAxesCombined,
  CheckCircle2,
  ChevronDown,
  ChevronRight,
  Download,
  Expand,
  Grid2X2,
  Info,
  Keyboard,
  Layers3,
  Moon,
  Network,
  PanelLeftOpen,
  Redo2,
  Share2,
  Sun,
  TriangleAlert,
  Undo2,
  Upload,
  X,
} from 'lucide-react'
import '@fontsource-variable/manrope/index.css'
import '@fontsource/ibm-plex-mono/latin-400.css'
import './style.css'
import { type Chart, type Session, type Target, type Model, type Mode, modes } from './model'
import { type Result } from './engine'
import { type Hover, type Plots, Plot, chartInfo, chartsFor, colors } from './plots'
import { type Edit, Editor, Modal } from './controls'
import { Analysis, Diagnostics, Explore, lessons } from './learn'
import { defaultAnalysisChart, exampleKeys, examples, initial, preset, type Example } from './presets'
import { fromHash } from './exchange'
import { Term, momentInfo, occupationInfo } from './definitions'
import { sampling } from './zoom'
import { AxisSettings, type AxisSelection } from './axes'
import { About, MouseHelp } from './help'

const Transfer = lazy(() => import('./transfer'))
type Dialog = 'examples' | 'import' | 'export' | 'share' | 'snapshots' | 'checks' | 'freeze'
type Output = {
  result: Result
  snapshots: Result[]
  id: number
  error?: string
  model: Model
  plane: Session['plane']
}
function useCalculation(s: Session) {
  const [out, setOut] = useState<Output>(),
    [error, setError] = useState(''),
    [busy, setBusy] = useState(true)
  const seq = useRef(0)
  const enqueue = useRef<(s: Session, id: number) => void>(() => {})
  useEffect(() => {
    const w = new Worker(new URL('./worker.ts', import.meta.url), { type: 'module' })
    // Keep at most one waiting calculation. Sliders can outpace dense tables.
    let active: Session | undefined, queued: (() => void) | undefined
    enqueue.current = (s, id) => {
      const start = () => {
        if (id !== seq.current) return
        active = s
        w.postMessage({
          model: s.model,
          plane: s.plane,
          snapshots: s.snapshots,
          zoom: s.zoom,
          imagDomain: s.zoomY?.plane,
          detail: true,
          id,
        })
      }
      if (active) queued = start
      else start()
    }
    w.onmessage = ({ data }: MessageEvent<Output>) => {
      if (data.id === seq.current && active) {
        if (data.error) setError(data.error)
        else {
          setOut({ ...data, model: active.model, plane: active.plane })
          setError('')
        }
        setBusy(false)
      }
      active = undefined
      queued?.()
      queued = undefined
    }
    w.onerror = (e) => {
      active = undefined
      queued = undefined
      setError(e.message || 'The calculation worker could not start.')
      setBusy(false)
    }
    return () => w.terminate()
  }, [])
  // Cropping an existing trace and changing a vertical scale stay synchronous.
  const coverage = JSON.stringify([s.model, ...s.snapshots].map((m) => sampling(m, s.zoom)))
  useLayoutEffect(() => {
    const id = ++seq.current
    setBusy(true)
    const timer = setTimeout(() => enqueue.current(s, id), 35)
    return () => clearTimeout(timer)
  }, [s.model, s.plane, s.snapshots, s.zoom.plane, s.zoomY?.plane, coverage])
  return { out, error, busy }
}
const starts: Record<Mode, Example> = { raw: 'atom', impurity: 'finite', dmft: 'fkMetal' }
const modeIcons = { raw: ActivityIcon, impurity: Atom, dmft: Network }
const modeKeys = Object.keys(modes) as Mode[]
const examplesByMode: Record<Mode, Example[]> = { raw: [], impurity: [], dmft: [] }
for (const id of exampleKeys) examplesByMode[preset(id).mode].push(id)
const views = { Overview: Grid2X2, Analysis: ChartNoAxesCombined }
const explorePage = () => new URLSearchParams(location.search).has('explore')
const helpPage = () => new URLSearchParams(location.search).has('help')
function startPage(explore: boolean): Session {
  return explore ? { ...initial(), view: 'Explore', model: preset(lessons[0].example) } : initial()
}
type UndoHistory = { past: Session[]; future: Session[]; key?: string; when: number }
const emptyHistory = (): UndoHistory => ({ past: [], future: [], when: 0 })
function ExampleGlyph({ name }: { name: string }) {
  const i = exampleKeys.indexOf(name as Example)
  const paths = [
    'M2 28H14V5M14 28H34V5M34 28H46',
    'M3 28H28V4M28 28H45',
    'M4 28V12M9 28L24 15L39 28M44 28V6',
    'M3 28V6Q19 9 24 28Q29 9 45 6V28',
    'M3 28Q20 25 24 3Q28 25 45 28',
    'M4 5Q10 32 19 5M29 5Q38 32 44 5',
    'M3 8L10 19M17 28V7M31 28V7M38 19L45 8',
    'M2 28C28 28 24 4 30 4S30 28 46 28',
    'M4 28V5M10 28Q24 8 38 28M44 28V5',
    'M1 28Q8 6 15 28M24 28V4M33 28Q40 6 47 28',
  ]
  return (
    <svg className="glyph" viewBox="0 0 48 34" width="48" height="34">
      <path d="M2 28H46" stroke="currentColor" opacity=".25" />
      {i < 1 || i === 10 ? (
        <g stroke="currentColor" strokeWidth="2">
          <path d={paths[0]} fill="none" />
          <circle cx={14} cy={6} r="2.2" fill="currentColor" />
          <circle cx={34} cy={6} r="2.2" fill="currentColor" />
        </g>
      ) : (
        <path
          d={
            paths[i] ??
            (i === 12 || i === 15
              ? 'M2 28Q10 3 19 23Q24 -10 29 23Q38 3 46 28'
              : 'M2 28Q11 -12 20 28M28 28Q37 -12 46 28')
          }
          stroke="currentColor"
          fill="none"
          strokeWidth="2"
          strokeLinejoin="round"
        />
      )}
    </svg>
  )
}
function ExampleDialog({
  model,
  load,
  close,
}: {
  model: Model
  load: (m: Model) => void
  close: () => void
}) {
  const [group, setGroup] = useState(model.mode)
  return (
    <Modal title="Load an example" close={close} wide>
      <div className="example-tabs" role="tablist" aria-label="Examples by model">
        {modeKeys.map((k, i) => {
          const Icon = modeIcons[k]
          return (
            <button
              key={k}
              id={`examples-${k}`}
              role="tab"
              aria-selected={group === k}
              aria-controls="example-options"
              tabIndex={group === k ? 0 : -1}
              autoFocus={model.mode === k}
              onClick={() => setGroup(k)}
              onKeyDown={(e) => {
                const n = modeKeys.length
                let next: number
                switch (e.key) {
                  case 'ArrowLeft':
                    next = (i + n - 1) % n
                    break
                  case 'ArrowRight':
                    next = (i + 1) % n
                    break
                  case 'Home':
                    next = 0
                    break
                  case 'End':
                    next = n - 1
                    break
                  default:
                    return
                }
                e.preventDefault()
                setGroup(modeKeys[next])
                document.getElementById(`examples-${modeKeys[next]}`)?.focus()
              }}
            >
              <Icon />
              {modes[k]}
              <span aria-hidden="true">{examplesByMode[k].length}</span>
            </button>
          )
        })}
      </div>
      <div
        className="example-grid"
        id="example-options"
        role="tabpanel"
        aria-labelledby={`examples-${group}`}
      >
        {examplesByMode[group].map((id) => (
          <button
            key={id}
            aria-current={model.source === id ? 'true' : undefined}
            onClick={() => load(preset(id))}
          >
            <ExampleGlyph name={id} />
            <div>
              <strong>{examples[id][0]}</strong>
              <small>{examples[id][1]}</small>
            </div>
            {model.source === id && <CheckCircle2 />}
          </button>
        ))}
      </div>
    </Modal>
  )
}

function App() {
  const [s, set] = useState<Session>(() => startPage(explorePage()))
  const exploring = s.view === 'Explore'
  const [help, setHelp] = useState(helpPage)
  const [shift, setShift] = useState(false)
  const about = useRef<HTMLDialogElement>(null)
  const helpLink = useRef<HTMLAnchorElement>(null)
  const wasHelping = useRef(false)
  const [dialog, open] = useState<Dialog>(),
    [expanded, expand] = useState<Chart>(),
    [target, setTarget] = useState<Target>('raw')
  const [hidden, hide] = useState(false),
    [hover, setHover] = useState<Hover>(),
    [notice, notify] = useState('')
  const [single, setSingle] = useState<Chart>()
  const [axes, setAxes] = useState<AxisSelection>()
  const { bare, other } = s
  const m = s.model
  const { out, error, busy } = useCalculation(s),
    v = out?.result
  const history = useRef(emptyHistory())
  const previous = useRef<
    { session: Session; history: UndoHistory; hidden: boolean; hash: string } | undefined
  >(undefined)
  const activeHash = useRef('')
  const modesSaved = useRef<Partial<Record<Mode, Model>>>({})
  const patch = (change: Partial<Session>) => set((prev) => ({ ...prev, ...change }))
  function commit(change: Partial<Session>, key?: string) {
    const h = history.current
    if (!key || key !== h.key || performance.now() - h.when > 700) {
      h.past.push(s)
      if (h.past.length > 75) h.past.shift()
    }
    h.key = key
    h.when = performance.now()
    h.future = []
    patch(change)
  }
  const edit: Edit = (change, key) => {
    const updated = { ...m, ...change }
    if (
      m.source &&
      ['sigma', 'lattice', 'scale', 'dos', 'equalVariance', 'hartree', 'mu', 'delta', 'level', 'raw'].some(
        (x) => x in change,
      ) &&
      !('source' in change) &&
      key !== 'share' &&
      key !== 'atomU'
    ) {
      updated.source = undefined
    }
    if (
      m.iterations &&
      ['u', 'seed', 'mixing', 'sigma', 'lattice', 'scale', 'equalVariance'].some((x) => x in change)
    )
      updated.iterations = 0
    let zoom = s.zoom
    if (updated.range !== m.range) zoom = { iw: zoom.iw, tail: zoom.tail, tau: zoom.tau }
    if (updated.beta !== m.beta) zoom = { ...zoom, tau: undefined, iw: undefined, tail: undefined }
    else if (updated.count !== m.count) zoom = { ...zoom, iw: undefined, tail: undefined }
    commit({ model: updated, zoom }, key)
  }
  function undo(redo = false) {
    const h = history.current,
      next = (redo ? h.future : h.past).pop()
    if (!next) return
    if (redo) h.past.push(s)
    else h.future.push(s)
    h.key = undefined
    set(next)
    setHover(undefined)
  }
  function restore(value: Session) {
    if ((value.view === 'Explore') !== exploring) {
      window.history.pushState(null, '', value.view === 'Explore' ? '?explore' : location.pathname)
      enterPage(value.view === 'Explore', value)
    } else commit({ zoomY: {}, zoomAxes: {}, ...value })
    open(undefined)
    expand(undefined)
    setHover(undefined)
  }
  function load(model: Model, lesson?: number) {
    if (!exploring && m.mode !== model.mode) modesSaved.current[m.mode] = m
    restore({
      ...s,
      model,
      zoom: {},
      zoomY: {},
      zoomAxes: {},
      extra: defaultAnalysisChart,
      other: undefined,
      analysis: undefined,
      plane: 'G',
      view: lesson === undefined ? 'Overview' : 'Explore',
      lesson: lesson ?? 0,
    })
  }
  function mode(k: Mode) {
    if (k !== m.mode) load(modesSaved.current[k] ?? preset(starts[k]))
  }
  // The guided page has a separate editor, snapshots and undo history.
  function enterPage(explore: boolean, value?: Session) {
    if (explore !== exploring) {
      const saved = previous.current
      previous.current = { session: s, history: history.current, hidden, hash: activeHash.current }
      history.current = saved?.history ?? emptyHistory()
      if (value && saved) {
        history.current.past.push(saved.session)
        history.current.future = []
        history.current.key = undefined
      }
      hide(!value && !!saved?.hidden)
      set(value ?? { ...(saved?.session ?? startPage(explore)), dark: s.dark })
    } else if (value) {
      history.current = emptyHistory()
      set(value)
    }
    activeHash.current = location.hash
    setAxes(undefined)
    open(undefined)
    expand(undefined)
    setHover(undefined)
    notify('')
  }
  function navigate(e: React.MouseEvent<HTMLAnchorElement>) {
    if (e.metaKey || e.ctrlKey || e.shiftKey || e.altKey || e.button !== 0) return
    e.preventDefault()
    if (help || e.currentTarget.search === '?help') return toggleHelp()
    window.history.pushState(null, '', e.currentTarget.href)
    enterPage(!exploring)
  }
  function toggleHelp() {
    if (!help) {
      window.history.pushState({ fromWorkspace: true }, '', '?help')
      setHover(undefined)
      setHelp(true)
    } else if (window.history.state?.fromWorkspace) window.history.back()
    else {
      window.history.replaceState(null, '', location.pathname)
      setHelp(false)
    }
  }
  useLayoutEffect(() => {
    if (help) window.scrollTo(0, 0)
    else if (wasHelping.current && !expanded && !dialog && !axes)
      helpLink.current?.focus({ preventScroll: true })
    wasHelping.current = help
  }, [help, expanded, dialog, axes])
  useEffect(() => {
    document.title = `${help ? 'Mouse & keyboard · ' : exploring ? 'Explore · ' : ''}Zeleno · Green's Functions Playground`
  }, [help, exploring])
  useEffect(() => {
    window.scrollTo(0, 0)
  }, [exploring])
  useEffect(() => {
    const visit = () => {
      about.current?.close()
      // Returning from help must not reload the original shared experiment.
      const showHelp = helpPage()
      setHelp(showHelp)
      if (showHelp) {
        setHover(undefined)
        return
      }
      const explore = explorePage()
      if (explore === exploring && location.hash === activeHash.current) return
      try {
        const savedHash = explore === exploring ? activeHash.current : previous.current?.hash
        const shared = location.hash && location.hash !== savedHash ? fromHash(location.hash) : undefined
        if (shared && (shared.view === 'Explore') !== explore)
          window.history.replaceState(
            null,
            '',
            (shared.view === 'Explore' ? '?explore' : location.pathname) + location.hash,
          )
        enterPage(shared ? shared.view === 'Explore' : explore, shared)
      } catch {
        notify('Unable to read the experiment link. Please check that it is complete.')
      }
    }
    if (!help && location.hash !== activeHash.current) visit()
    window.addEventListener('popstate', visit)
    return () => window.removeEventListener('popstate', visit)
  }, [s, hidden, help])
  const key = useEffectEvent((e: KeyboardEvent) => {
    if (e.key === 'Shift') return setShift(true)
    if (about.current?.open || (!help && (axes || dialog || document.querySelector('[role="dialog"]'))))
      return
    const editing =
      e.target instanceof HTMLElement &&
      (e.target.isContentEditable || e.target.matches('input, textarea, select'))
    if (
      (!editing && e.key === '?' && !e.metaKey && !e.ctrlKey && !e.altKey) ||
      (help && e.key === 'Escape')
    ) {
      e.preventDefault()
      if (!e.repeat) toggleHelp()
      return
    }
    if (help) return
    if (e.key === 'Escape') expand(undefined)
    if (!editing && (e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'z') {
      e.preventDefault()
      undo(e.shiftKey)
    }
  })
  useEffect(() => {
    const release = (e: KeyboardEvent | FocusEvent) => {
      if (e.type === 'blur' || (e instanceof KeyboardEvent && e.key === 'Shift')) setShift(false)
    }
    window.addEventListener('keydown', key)
    window.addEventListener('keyup', release)
    window.addEventListener('blur', release)
    return () => {
      window.removeEventListener('keydown', key)
      window.removeEventListener('keyup', release)
      window.removeEventListener('blur', release)
    }
  }, [])
  useEffect(() => {
    if (notice) {
      const t = setTimeout(() => notify(''), 4500)
      return () => clearTimeout(t)
    }
  }, [notice])
  const close = () => open(undefined)
  function saveSnap() {
    if (s.snapshots.length >= 8) {
      notify('Remove a snapshot before adding a ninth.')
      return
    }
    commit({ snapshots: [...s.snapshots, m] })
    notify(`S${s.snapshots.length + 1} · ${m.name} saved for comparison`)
  }
  function importTo(t: Target) {
    setTarget(t)
    open('import')
  }
  function exportChart(c?: Chart) {
    setSingle(c)
    open('export')
  }
  const options =
    s.analysis ??
    (s.view === 'Analysis'
      ? { kind: 'iw' as const, frac: 0.1, damped: false, partial: false, correct: false }
      : undefined)
  const probeRows = v && options ? v.fields[options.kind] : undefined
  const p: Plots | undefined = v && {
    v,
    m: out!.model,
    snaps: out!.snapshots,
    plane: out!.plane,
    dark: s.dark,
    zoom: s.zoom,
    zoomY: s.zoomY,
    zoomAxes: s.zoomAxes,
    configure: setAxes,
    hover,
    setHover,
    showBare: bare,
    damped: s.view === 'Explore' || options?.damped,
    showPartial: s.view === 'Explore' || options?.partial,
    tailCorrect: options?.correct,
    kernel:
      probeRows && options
        ? { kind: options.kind, point: probeRows[Math.round((probeRows.length - 1) * options.frac)][0] }
        : undefined,
    setZoom: (c, x, y, axis) => {
      setHover(undefined)
      patch({
        zoom: { ...s.zoom, [c]: x },
        zoomY: { ...s.zoomY, [c]: y },
        ...(axis && { zoomAxes: { ...s.zoomAxes, [c]: axis } }),
      })
    },
    selectPlane: (plane) => patch({ plane }),
    drag: (target, i, x, w) => {
      if (m.mode !== out!.model.mode || m[target][i]?.kind !== 'Pole') return
      edit(
        {
          [target]: m[target].map((a, j) => (j === i ? { ...a, e: x, w: a.w < 0 ? -w : w } : a)),
          source: undefined,
        },
        'drag' + target + i,
      )
    },
    expand: (c) => {
      expand(c)
      setHover(undefined)
    },
    exportChart,
  }
  const primary: Chart[] = ['density', 'real', 'iw', 'tau', 'plane', 'time']
  const showError = error && !busy
  const isLive = m.iterations > 0
  return (
    <div
      className={'app' + (s.dark ? ' dark' : '') + (hidden ? ' closed' : '')}
      data-shift={shift || undefined}
    >
      <header className="top">
        <div className="brand">
          <img width={35} height={35} src={`${import.meta.env.BASE_URL}mark.svg`} alt="" />
          Zeleno<span>Green's Functions Playground</span>
        </div>
        {help || exploring ? (
          <a
            className="page-link back"
            href={help && exploring ? '?explore' : location.pathname}
            onClick={navigate}
          >
            <ArrowLeft /> Back to {help && exploring ? 'Explore' : 'playground'}
          </a>
        ) : (
          <nav className="modes" aria-label="Physical model">
            {modeKeys.map((k) => {
              const Icon = modeIcons[k]
              return (
                <button key={k} aria-pressed={m.mode === k} onClick={() => mode(k)}>
                  <Icon />
                  {modes[k]}
                </button>
              )
            })}
          </nav>
        )}
        <div className="actions">
          {!help && !exploring && (
            <a className="page-link" href="?explore" onClick={navigate}>
              <BookOpen /> Explore
            </a>
          )}
          <button
            className="plain about-button"
            title="About"
            aria-haspopup="dialog"
            onClick={() => about.current?.showModal()}
          >
            <Info />
            <span>About</span>
          </button>
          <button className="icon" title="Toggle theme" onClick={() => patch({ dark: !s.dark })}>
            {s.dark ? <Sun /> : <Moon />}
          </button>
          {!help && (
            <>
              <button
                className="plain"
                title="Import data"
                onClick={() => importTo(m.mode === 'raw' ? 'raw' : 'sigma')}
              >
                <Upload />
                <span>Import</span>
              </button>
              <button onClick={() => open('share')} title="Share experiment">
                <Share2 />
                <span>Share</span>
              </button>
              <button className="primary" title="Export" onClick={() => exportChart()}>
                <Download />
                <span>Export</span>
                <ChevronDown />
              </button>
            </>
          )}
        </div>
      </header>
      <About ref={about} />
      {help && <MouseHelp />}
      {/* Keep editor drafts and plots, and suspend their shortcuts while reading help. */}
      <Activity mode={help ? 'hidden' : 'visible'}>
        <div className="workspace" key={exploring ? 'explore' : 'playground'}>
          {!hidden && (
            <div className="sidebar">
              <div className="edit-scroll">
                {exploring ? (
                  <div className="lesson-model">
                    <small>{modes[m.mode]}</small>
                    <strong>{m.name}</strong>
                  </div>
                ) : (
                  <button className="example" onClick={() => open('examples')} title="Choose an example">
                    <ExampleGlyph name={m.source ?? 'atom'} />
                    <div className="grow">
                      <small>{m.source ? 'Example' : m.iterations ? 'Solver' : 'Editable model'}</small>
                      <strong>{m.name}</strong>
                    </div>
                    <ChevronDown />
                  </button>
                )}
                <Editor
                  key={m.mode}
                  {...{ m, edit, busy }}
                  v={error ? undefined : v}
                  hide={() => hide(true)}
                  freeze={() => open('freeze')}
                  openImport={importTo}
                />
              </div>
              {v && (
                <button
                  className="stats plain"
                  disabled={!!error || busy}
                  onClick={() => open('checks')}
                  aria-label="Show numerical checks"
                >
                  <div className="section-title">
                    Observables <span className="spacer" />
                    <ChevronRight />
                  </div>
                  <div className="values">
                    {[
                      ['M₀', v.moments[0]],
                      ['M₁', v.moments[1]],
                      ['n', v.occupation],
                    ].map(([label, n], k) => (
                      <div key={label}>
                        <Term info={k === 2 ? occupationInfo(out!.model.beta) : momentInfo(k)}>
                          <i>{label}</i>
                          <code>{(n as number).toFixed(4)}</code>
                        </Term>
                      </div>
                    ))}
                  </div>
                  <span className={v.bad || v.badInput ? 'status warn' : 'status'}>
                    {v.bad || v.badInput ? (
                      <>
                        <TriangleAlert /> Check causality
                      </>
                    ) : (
                      <>
                        <CheckCircle2 /> Sampled checks passed
                      </>
                    )}
                  </span>
                </button>
              )}
            </div>
          )}
          <main>
            <div className="toolbar">
              {hidden && (
                <button className="icon" onClick={() => hide(false)} title="Show editor">
                  <PanelLeftOpen />
                </button>
              )}
              {exploring ? (
                <h1 className="explore-title">
                  <BookOpen /> Guided experiments
                </h1>
              ) : (
                <nav className="views">
                  {(Object.keys(views) as (keyof typeof views)[]).map((k) => {
                    const Icon = views[k]
                    return (
                      <button key={k} aria-pressed={s.view === k} onClick={() => patch({ view: k })}>
                        <Icon />
                        {k}
                      </button>
                    )
                  })}
                </nav>
              )}
              <div className="spacer" />
              {busy && <span className="busy" aria-label="Computing" />}
              <a
                className="page-link help-link"
                ref={helpLink}
                href="?help"
                onClick={navigate}
                aria-label="Mouse & keyboard"
                aria-keyshortcuts="?"
                title="Mouse & keyboard (?)"
              >
                <Keyboard />
                <span>Mouse &amp; keyboard</span>
              </a>
              <button
                className="icon"
                title="Undo"
                disabled={!history.current.past.length}
                onClick={() => undo()}
              >
                <Undo2 />
              </button>
              <button
                className="icon"
                title="Redo"
                disabled={!history.current.future.length}
                onClick={() => undo(true)}
              >
                <Redo2 />
              </button>
              <span className="divider" />
              <button
                className="plain snap"
                title="Save snapshot"
                disabled={busy || !!error}
                onClick={saveSnap}
              >
                <Camera />
                <span>Snapshot</span>
              </button>
              {s.snapshots.length > 0 && (
                <button className="count" title="Manage snapshots" onClick={() => open('snapshots')}>
                  <Layers3 />
                  {s.snapshots.length}
                </button>
              )}
              <button
                className="icon full"
                title="Presentation mode"
                onClick={() => {
                  if (document.fullscreenElement) void document.exitFullscreen()
                  else document.documentElement.requestFullscreen().catch(() => hide(true))
                }}
              >
                <Expand />
              </button>
            </div>
            {showError && (
              <div className="alert" role="alert">
                <TriangleAlert />
                {error} {v ? 'Plots show the last valid result.' : ''}
              </div>
            )}
            {!showError && (v?.bad || v?.badInput) && (
              <div className="alert">
                <TriangleAlert /> A sampled causality check failed or was inconclusive.
                <button className="plain" onClick={() => open('checks')}>
                  Inspect
                </button>
              </div>
            )}
            {m.data && (
              <div className="row compare-note">
                <span className="grow">
                  Comparing {m.data.name} · {m.data.rows.length} {chartInfo[m.data.chart][0]} samples
                  {m.data.scale !== undefined &&
                    ` · ${['iw', 'tau'].includes(m.data.chart) ? 'β' : 'η'} = ${m.data.scale}`}
                </span>
                <button
                  className="icon"
                  aria-label="Remove comparison"
                  onClick={() => edit({ data: undefined })}
                >
                  <X />
                </button>
              </div>
            )}
            {!v && !error && <div className="loading">Preparing Zeleno…</div>}
            {p && s.view === 'Overview' && (
              <>
                <div className="overview">
                  {primary.map((c) => (
                    <Plot key={c} p={p} c={c} />
                  ))}
                </div>
                <div className="below">
                  <span>
                    {m.mode === 'raw' ? 'Drag a pole to edit · ' : ''}Drag to zoom · Shift-drag to pan · Drag
                    or scroll on an axis to rescale · Double-click to reset
                  </span>
                  {m.eta > 0 && v?.fields.density.some((r) => Number.isFinite(r[2]) && r[2] !== 0) && (
                    <label className="check">
                      <input type="checkbox" checked={!!bare} onChange={() => patch({ bare: !bare })} />{' '}
                      Unbroadened continuum
                    </label>
                  )}
                </div>
                {m.mode !== 'raw' && (
                  <div className="analysis-grid derived">
                    {(['sigma', 'delta', 'weiss', ...(m.mode === 'dmft' ? ['dos'] : [])] as Chart[]).map(
                      (c) => (
                        <Plot c={c} key={c} p={p} />
                      ),
                    )}
                  </div>
                )}
                <div className="strip">
                  {chartsFor(m.mode)
                    .filter((c) => ['cumulative', 'tail', 'resolution'].includes(c))
                    .map((c) => (
                      <button
                        key={c}
                        aria-pressed={c === other}
                        onClick={() => patch({ other: c === other ? undefined : c })}
                      >
                        {chartInfo[c][0]}
                      </button>
                    ))}
                </div>
                {other && other !== 'time' && (
                  <div className="single">
                    <Plot p={p} c={other} />
                  </div>
                )}
              </>
            )}
            {p && s.view === 'Analysis' && (
              <Analysis
                p={p}
                edit={edit}
                extra={s.extra}
                choose={(extra) => patch({ extra })}
                options={options}
                setOptions={(analysis) => patch({ analysis })}
              />
            )}
            {p && s.view === 'Explore' && (
              <Explore
                p={p}
                edit={edit}
                lesson={s.lesson}
                change={(n, m) => load(m, n)}
                correct={!!options?.correct}
                toggle={() =>
                  patch({
                    analysis: {
                      kind: 'iw',
                      frac: 0.1,
                      damped: false,
                      partial: true,
                      ...options,
                      correct: !options?.correct,
                    },
                  })
                }
              />
            )}
            {p && (
              <footer>
                <span>Zeleno · Scalar fermionic Green’s functions</span>
                <button className="plain" onClick={() => open('checks')}>
                  Numerics & conventions <ChevronRight />
                </button>
              </footer>
            )}
          </main>
        </div>
        {expanded && p && (
          <div
            className="veil enlarged"
            onMouseDown={(e) => {
              if (e.target === e.currentTarget) expand(undefined)
            }}
          >
            <Plot c={expanded} p={{ ...p, expanded: true }} />
          </div>
        )}
        {axes && p && <AxisSettings selection={axes} p={p} close={() => setAxes(undefined)} />}
        {dialog === 'examples' && <ExampleDialog model={m} load={load} close={close} />}
        {dialog === 'checks' && v && (
          <Modal title="Numerical diagnostics" close={close}>
            <Diagnostics m={out!.model} v={v} />
          </Modal>
        )}
        {dialog === 'snapshots' && (
          <Modal title="Snapshots" close={close}>
            <p>
              Dashed curves overlay each saved G. For complex traces the comparison uses the imaginary part.
            </p>
            {s.snapshots.map((a, i) => (
              <div className="snapshot" key={i}>
                <b style={{ color: colors[i + 2] }}>S{i + 1}</b>
                <span className="grow">
                  {a.name} · β {a.beta} · η {a.eta}
                </span>
                <button onClick={() => load(a, exploring ? s.lesson : undefined)}>Restore</button>
                <button
                  className="icon"
                  title="Delete snapshot"
                  onClick={() => {
                    commit({ snapshots: s.snapshots.filter((_, k) => k !== i) })
                    if (s.snapshots.length === 1) close()
                  }}
                >
                  <X />
                </button>
              </div>
            ))}
          </Modal>
        )}
        {dialog === 'freeze' && v && (
          <Modal title="Freeze hybridization" close={close}>
            <p>
              Keep this lattice calculation as a fixed bath. The impurity starts with the same G at every
              frequency. Add or remove bath and self-energy components independently.
            </p>
            {isLive && <p>The live self-energy is frozen at step {m.iterations}.</p>}
            <button
              className="primary"
              onClick={() => {
                load({
                  ...m,
                  mode: 'impurity',
                  source: undefined,
                  iterations: 0,
                  name: 'Frozen ' + m.lattice + ' bath',
                  level: v.latticeMean ?? 0,
                  delta: [],
                  sigma: isLive ? [] : m.sigma,
                  frozen: { input: { ...m, data: undefined }, delta: true, sigma: isLive },
                })
              }}
            >
              Transfer to impurity
            </button>
          </Modal>
        )}
        {(dialog === 'import' || dialog === 'share' || dialog === 'export') && (
          <Suspense fallback={<div className="veil">Opening…</div>}>
            <Transfer {...{ dialog, s, p, single, target, close, restore }} invalid={!!error || busy} />
          </Suspense>
        )}
        {notice && (
          <div className="toast" role="status">
            {notice}
          </div>
        )}
      </Activity>
    </div>
  )
}
createRoot(document.getElementById('root')!).render(<App />)
