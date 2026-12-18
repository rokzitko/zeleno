import { useRef, useState } from 'react'
import { Copy, Download, FileUp } from 'lucide-react'
import { strToU8, zipSync } from 'fflate'
import { Modal, NumberBox } from './controls'
import {
  type Target,
  type Session,
  type Chart,
  type Triple,
  type Part,
  part,
  pole,
  targetNames,
} from './model'
import { chartInfo, chartsFor, type Plots } from './plots'
import { traceRows } from './zoom'
import {
  hasPrivateData,
  link,
  readSession,
  readMeasure,
  rows,
  toParts,
  checkGrid,
  sampled,
  validateMesh,
} from './exchange'
import { Figure, initialFigure, renderFigure, type FigureSpec } from './figures'

interface Props {
  dialog: 'import' | 'export' | 'share'
  s: Session
  p?: Plots
  single?: Chart
  target: Target
  restore: (s: Session) => void
  invalid: boolean
  close: () => void
}
const filebase = 'zeleno-'
function save(name: string, content: Blob | string) {
  const a = document.createElement('a')
  a.href = URL.createObjectURL(
    typeof content === 'string' ? new Blob([content], { type: 'text/plain;charset=utf-8' }) : content,
  )
  a.download = filebase + name
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 10000)
}
function Share({ s }: { s: Session }) {
  const [consent, setConsent] = useState(false),
    [copied, setCopied] = useState(false)
  const privateData = hasPrivateData(s)
  let url = '',
    error = ''
  if (consent || !privateData)
    try {
      url = link(s, location.href)
    } catch (e) {
      error = (e as Error).message
    }
  return (
    <>
      <p>
        Reopen this model with its component settings, comparison snapshots and axis ranges. The experiment is
        encoded in the URL fragment. Anyone with the link can read it.
      </p>
      {location.hostname === '127.0.0.1' || location.hostname === 'localhost' ? (
        <p>
          Local preview: this URL works on a machine serving the playground at the same address. After
          deployment, copy the link from the public site.
        </p>
      ) : null}
      {privateData && (
        <label className="check">
          <input checked={consent} onChange={() => setConsent(!consent)} type="checkbox" />
          Include all embedded tables and imported data in this link
        </label>
      )}
      {error && <p className="err">{error}</p>}
      {url && (
        <textarea
          aria-label="Experiment URL"
          readOnly
          rows={4}
          value={url}
          onFocus={(e) => e.target.select()}
        />
      )}
      <div className="row end">
        <button onClick={() => save('experiment.json', JSON.stringify(s, null, 2))}>
          <Download /> Save JSON
        </button>
        <button
          className="primary"
          disabled={!url}
          onClick={async () => {
            try {
              await navigator.clipboard.writeText(url)
              setCopied(true)
            } catch {
              document.querySelector('textarea')?.select()
            }
          }}
        >
          <Copy />
          {copied ? 'Copied' : 'Copy link'}
        </button>
      </div>
    </>
  )
}

const kinds = {
  density: 'Density · E, ρ(E)',
  poles: 'Discrete lines · E, W',
  imag: 'Signed imaginary part · E, Im F',
  overlay: 'Compare A · ω, A(ω)',
  real: 'Compare Gᴿ · ω, Re, Im',
  iw: 'Compare G(iωₙ) · ωₙ, Re, Im',
  tau: 'Compare G(τ) · τ, Re [, Im]',
  sigma: 'Compare Σᴿ · ω, Re, Im',
  delta: 'Compare Δᴿ · ω, Re, Im',
  native: 'Zeleno scalar spectrum',
  session: 'Playground JSON',
}
type Kind = keyof typeof kinds
function Import({ s, restore, target }: Props) {
  const [value, setValue] = useState(''),
    [name, setName] = useState('Pasted data'),
    [err, setErr] = useState('')
  const [to, setTo] = useState(target),
    [kind, setKind] = useState<Kind>('density'),
    [append, setAppend] = useState(false)
  const m = s.model
  const input = (str: string, filename = 'Pasted data') => {
    setErr('')
    setName(filename)
    setValue(str)
    if (str.trim().startsWith('{')) setKind('session')
    if (str.trim().startsWith('zeleno-spectrum-')) setKind('native')
    const header = str.trim().match(/^# zeleno-v[12] (iw|real|tau) /)
    if (header) setKind(header[1] as Kind)
  }
  const load = async (file?: File) => {
    if (!file) return
    if (file.size > 12_000_000) {
      setErr('Please use a file smaller than 12 MB.')
      return
    }
    input(await file.text(), file.name)
  }
  const apply = () => {
    try {
      if (kind === 'session') {
        restore(readSession(value))
        return
      }
      const base = { ...s, view: 'Overview' as const, plane: 'G' as const, zoom: {}, zoomY: {}, zoomAxes: {} }
      const header = value.trim().match(/^# zeleno-v[12] (iw|real|tau) (\S+) (\S+)/)
      const unit = value.match(/"unit"\s+"([^"]+)"/)?.[1] ?? m.unit
      if (['iw', 'real', 'tau', 'delta', 'sigma', 'overlay'].includes(kind)) {
        const values = rows(value)
        const chart = kind === 'overlay' ? 'density' : (kind as Chart)
        if (m.mode === 'raw' && (chart === 'delta' || chart === 'sigma'))
          throw new Error('Switch to single impurity or DMFT for this comparison.')
        if (header && header[2] !== 'fermion') throw new Error('Only fermionic tables are supported.')
        const domain = chart === 'iw' || chart === 'tau' ? chart : 'real'
        if (header && header[1] !== domain)
          throw new Error('Declared domain differs from the selected quantity.')
        const scale = header ? +header[3] : domain === 'real' ? m.eta : m.beta
        if (!Number.isFinite(scale) || scale < 0 || (domain !== 'real' && scale === 0))
          throw new Error('Invalid header scale.')
        if (header && Math.abs(scale - (domain === 'real' ? m.eta : m.beta)) > 1e-10)
          throw new Error(`Set ${domain === 'real' ? 'η' : 'β'} to ${scale} to compare at the same scale.`)
        if (unit !== m.unit) throw new Error(`Energy unit mismatch: ${unit} vs ${m.unit}.`)
        if (chart === 'density' && values[0].length !== 2)
          throw new Error('Expected two columns: frequency and spectral density.')
        if (values[0].length !== 3 && chart !== 'tau' && chart !== 'density')
          throw new Error('Expected three columns: coordinate, real part and imaginary part.')
        checkGrid(values)
        if (header)
          validateMesh(
            domain,
            scale,
            values.map((r) => r[0]),
          )
        const data = values.map(([x, re, im = 0]): Triple => [x, re, im])
        restore({ ...base, model: { ...m, data: { chart, name, rows: data, scale } } })
        return
      }
      let parts: Part[]
      if (kind === 'native') parts = toParts(readMeasure(value))
      else {
        const values = rows(value)
        if (values[0].length !== 2)
          throw new Error('Choose a two-column table or use a comparison for complex samples.')
        if (kind === 'poles') parts = values.map(([x, w]) => pole(x, w))
        else {
          if (values.length < 2) throw new Error('A continuum needs at least two knots.')
          checkGrid(values)
          parts = [
            { ...part('Custom'), xy: values.map(([x, y]) => [x, kind === 'imag' ? -y / Math.PI : y]), name },
          ]
        }
      }
      if (parts.length > 4096) throw new Error('The component editor supports up to 4096 elements.')
      if (!m.unrestricted && parts.some((c) => c.w < 0 || c.xy?.some((row) => row[1] < 0)))
        throw new Error('Negative weights: check the convention or enable unrestricted editing first.')
      if (append && unit !== m.unit) throw new Error('Set matching energy units before adding a component.')
      const mode =
        to === 'raw'
          ? 'raw'
          : to === 'dos'
            ? 'dmft'
            : to === 'delta' || m.mode === 'raw'
              ? 'impurity'
              : m.mode
      const frozen =
        mode === 'impurity' && m.frozen ? { ...m.frozen, ...(!append ? { [to]: false } : {}) } : undefined
      const updated = {
        ...m,
        mode,
        name,
        unit,
        imported: true,
        source: undefined,
        iterations: 0,
        [to]: append ? [...m[to], ...parts] : parts,
        frozen: frozen?.sigma || frozen?.delta ? frozen : undefined,
        lattice: to === 'dos' ? 'Custom' : m.lattice,
      }
      restore(readSession(JSON.stringify({ ...base, model: updated })))
    } catch (e) {
      setErr((e as Error).message)
    }
  }
  return (
    <>
      <div
        className="drop"
        onDragOver={(e) => e.preventDefault()}
        onDrop={(e) => {
          e.preventDefault()
          void load(e.dataTransfer.files[0])
        }}
      >
        <FileUp /> Drop a file here or choose a file
        <input type="file" aria-label="Data file" onChange={(e) => void load(e.target.files?.[0])} />
      </div>
      <p>Paste a table, CSV, TSV, Zeleno file or saved experiment. Data stays in this browser.</p>
      <textarea
        placeholder={'−1   0.5\n 1   0.5'.replace('−', '-')}
        rows={6}
        value={value}
        onChange={(e) => input(e.target.value)}
        aria-label="Paste data"
      />
      <div className="row">
        <label>
          Interpretation
          <select value={kind} onChange={(e) => setKind(e.target.value as Kind)}>
            {Object.entries(kinds).map(([k, v]) => (
              <option key={k} value={k}>
                {v}
              </option>
            ))}
          </select>
        </label>
      </div>
      {['density', 'poles', 'imag', 'native'].includes(kind) ? (
        <>
          <div className="row">
            <label>
              Target
              <select value={to} onChange={(e) => setTo(e.target.value as Target)}>
                {Object.entries(targetNames).map(([k, v]) => (
                  <option key={k} value={k}>
                    {v}
                  </option>
                ))}
              </select>
            </label>
            <label className="check">
              <input type="checkbox" checked={append} onChange={() => setAppend(!append)} /> Append to
              existing
            </label>
          </div>
          <p>
            Use E relative to μ for a raw spectrum. Poles use integrated weights. For Σ the dynamic measure is
            separate from the static term.
          </p>
        </>
      ) : (
        kind !== 'session' && (
          <p>
            Overlay samples on the existing model, without analytic continuation. Headerless tables use the
            current grid conventions.
          </p>
        )
      )}
      {err && <p className="err">{err}</p>}
      <div className="row end">
        <button className="primary" onClick={apply} disabled={!value.trim()}>
          Import {kind === 'session' ? 'experiment' : 'data'}
        </button>
      </div>
    </>
  )
}

function dataFile(p: Plots, field: keyof Plots['v']['fields'], format: string, bundle = false) {
  const { m, v } = p
  const dyson = bundle && ['real', 'sigma', 'delta'].includes(field)
  const fields = { ...v.fields, ...v.extended }
  const rows = dyson ? fields[field] : traceRows(v, field, p.zoom[field])
  const series = rows.filter((row, i) => {
    if (!m.eta && dyson) {
      // Reproduction uses the same frequencies for all Dyson inputs.
      if (m.iterations && m.seed === 'insulator' && row[0] === 0) return false
      return [fields.real, fields.sigma, fields.delta].every((trace) => trace[i].every(Number.isFinite))
    }
    return Number.isFinite(row[1]) && (['density', 'resolution'].includes(field) || Number.isFinite(row[2]))
  })
  if (format === 'Zeleno') {
    const domain = field === 'tau' || field === 'iw' ? field : 'real'
    return sampled(series, domain, domain === 'real' ? m.eta : m.beta)
  }
  const sep = format === 'CSV' ? ',' : format === 'TSV' ? '\t' : ' '
  const labels =
    field === 'density'
      ? ['energy', m.eta ? 'A_eta' : 'continuum']
      : field === 'resolution'
        ? v.text.raw
          ? ['half_width', 'height', 'window_mass']
          : ['half_width', 'height']
        : field === 'tau' || field === 'cumulative' || field === 'dos'
          ? [chartInfo[field][2], 'value']
          : [chartInfo[field][2], 'real', 'imaginary']
  return (
    `# ${field} · unit=${m.unit} beta=${m.beta} eta=${m.eta} mu=${m.mu}\n# ${labels.join(sep)}\n` +
    series.map((r) => r.slice(0, labels.length).join(sep)).join('\n') +
    '\n'
  )
}
const reproduce = `"""Run beside the exported files with numpy and zeleno installed."""
import json
from pathlib import Path
import numpy as np
import zeleno as z

root = Path(__file__).parent
m = json.loads((root / "experiment.json").read_text())["model"]
def spectrum(key):
    return z.read_spectrum(str(root / (key + ".zeleno")))

def calculate(x):
    if m["mode"] == "raw":
        return spectrum("raw")(x)
    def trace(key):
        _, r, i = np.loadtxt(root/(key+".dat"), unpack=True)
        return r+1j*i
    frozen = m.get("frozen", {})
    if m["iterations"]:
        # Replay the half-filled Bethe fixed-point iteration.
        d = m["scale"]*(2 if m["equalVariance"] else 1)
        a = m["u"]**2/4
        s = spectrum("seed")(x) if m["seed"] == "current" else a/x if m["seed"] == "insulator" else 0
        for _ in range(m["iterations"]):
            q = x-s
            g = 2/(q+np.sqrt(q-d)*np.sqrt(q+d))
            s = s + m["mixing"]*(a/(x-d*d*g/4)-s)
        q = x-s
        return 2/(q+np.sqrt(q-d)*np.sqrt(q+d))
    s = trace("sigma") if frozen.get("sigma") else spectrum("sigma")(x) + m["hartree"]
    q = x + m["mu"] - s
    if m["mode"] == "impurity":
        delta = trace("delta") if frozen.get("delta") else spectrum("delta")(x)
        return 1/(q-m["level"]-delta)
    dos = spectrum("dos")
    return dos(q)

re, real, imag = np.loadtxt(root/"real.dat", unpack=True)
g = calculate(re + 1j*m["eta"])
np.savetxt(root/"recalculated.dat", np.c_[re,g.real,g.imag])
print("Max |G_native - G_browser|:", np.max(abs(g-real-1j*imag)))
`
async function bundle(s: Session, p: Plots, svg: SVGSVGElement, f: FigureSpec) {
  const files: Record<string, Uint8Array> = {
    'experiment.json': strToU8(JSON.stringify(s, null, 2)),
    'reproduce.py': strToU8(reproduce),
    'README.txt': strToU8(
      `Zeleno · Green's Functions Playground · ${p.m.name}\nImport experiment.json to restore the workspace. Recalculate the active model's retarded trace with reproduce.py. Native integrations may differ from the interactive quadrature for dense singular tables. The JSON is authoritative for snapshots, static terms, display parameters and live iterations.\n${p.v.notes.join('\n')}\n`,
    ),
    'figure.pdf': new Uint8Array(await (await renderFigure(svg, f, p, 'PDF')).arrayBuffer()),
  }
  for (const [k, text] of Object.entries(p.v.text))
    if (text && !(p.m.mode === 'raw' && k !== 'raw')) files[k + '.zeleno'] = strToU8(text)
  if (p.v.seed) files['seed.zeleno'] = strToU8(p.v.seed)
  for (const c of chartsFor(p.m.mode))
    if (c !== 'plane' && c !== 'kernel') files[c + '.dat'] = strToU8(dataFile(p, c, 'DAT', true))
  save('experiment.zip', new Blob([new Uint8Array(zipSync(files))], { type: 'application/zip' }))
}

function Export({ s, p, single, invalid }: { s: Session; p: Plots; single?: Chart; invalid: boolean }) {
  const [tab, setTab] = useState('Figure')
  const [f, setFigure] = useState<FigureSpec>(
    single ? { ...initialFigure, selected: [single], width: 85, height: 65 } : initialFigure,
  )
  const update = (patch: Partial<FigureSpec>) => setFigure({ ...f, ...patch })
  const svg = useRef<SVGSVGElement>(null)
  const [field, setField] = useState('real'),
    [format, fFormat] = useState('DAT')
  const [error, setError] = useState(''),
    [busy, setBusy] = useState(false)
  const charts = chartsFor(p.m.mode)
  const figureCharts: Chart[] = s.view === 'Analysis' ? [...charts, 'kernel'] : charts
  const measure = field.startsWith('measure:')
  const exportNow = async () => {
    setBusy(true)
    setError('')
    try {
      if (tab === 'Figure') save('figure.' + f.format.toLowerCase(), await renderFigure(svg.current!, f, p))
      else if (tab === 'Bundle') await bundle(s, p, svg.current!, f)
      else if (tab === 'Experiment') save('experiment.json', JSON.stringify(s, null, 2))
      else if (measure) {
        const key = field.slice(8) as Target
        const text = p.v.text[key]!.replace(/ 0\n/, ` 1\n"unit" ${JSON.stringify(p.m.unit)}\n`)
        save(key + '.zeleno', text)
      } else
        save(
          field + '.' + (format === 'Zeleno' ? 'txt' : format.toLowerCase()),
          dataFile(p, field as keyof Plots['v']['fields'], format),
        )
    } catch (e) {
      setError((e as Error).message)
    } finally {
      setBusy(false)
    }
  }
  return (
    <>
      <div className="tabs">
        {['Figure', 'Data', 'Experiment', 'Bundle'].map((t) => (
          <button key={t} aria-pressed={tab === t} onClick={() => setTab(t)}>
            {t}
          </button>
        ))}
      </div>
      {tab === 'Data' ? (
        <>
          <div className="row">
            <label>
              Quantity
              <select
                value={field}
                onChange={(e) => {
                  setField(e.target.value)
                  fFormat('DAT')
                }}
              >
                <optgroup label="Sampled curves">
                  {charts
                    .filter((k) => k !== 'plane')
                    .map((k) => (
                      <option key={k} value={k}>
                        {chartInfo[k][0]}
                      </option>
                    ))}
                </optgroup>
                <optgroup label="Native spectral measures">
                  {Object.entries(p.v.text)
                    .filter(([k, t]) => t && (p.m.mode !== 'raw' || k === 'raw'))
                    .map(([k]) => (
                      <option value={'measure:' + k} key={k}>
                        {targetNames[k as Target]} ·{' '}
                        {k === 'raw' && p.m.mode === 'impurity' ? 'reconstruction' : 'components'}
                      </option>
                    ))}
                </optgroup>
              </select>
            </label>
            {!measure && (
              <label>
                Table format
                <select value={format} onChange={(e) => fFormat(e.target.value)}>
                  {[
                    'DAT',
                    'CSV',
                    'TSV',
                    ...(['real', 'iw', 'tau', 'sigma', 'delta', 'weiss'].includes(field) ? ['Zeleno'] : []),
                  ].map((k) => (
                    <option key={k}>{k}</option>
                  ))}
                </select>
              </label>
            )}
          </div>
          <p>
            {measure
              ? 'Native scalar spectrum with bands, knots, powers, logs, poles and weights. Static terms and model settings are stored in the experiment JSON.'
              : 'Tables contain the full grid of finite samples, including any extra evaluations for wider axes. Imaginary time uses one interval [0, β]. Choose a native measure to retain exact discrete weights.'}
          </p>
        </>
      ) : tab === 'Experiment' ? (
        <p>
          Save the model, imported tables, snapshots and plot settings as a portable JSON experiment. Reopen
          using Import.
        </p>
      ) : (
        <>
          {tab === 'Bundle' && (
            <p>
              ZIP with model JSON, numerical tables, native spectral inputs, a PDF and a Python script for the
              active retarded trace. Frozen inputs use the tabulated complex values.
            </p>
          )}
          <div className="chart-list">
            {figureCharts.map((c) => (
              <button
                key={c}
                aria-pressed={f.selected.includes(c)}
                onClick={() => {
                  const selected = f.selected.includes(c)
                    ? f.selected.filter((x) => x !== c)
                    : [...f.selected, c]
                  if (selected.length && selected.length <= 6) update({ selected })
                }}
              >
                {chartInfo[c][0]}
              </button>
            ))}
          </div>
          <div className="export-options">
            <div>
              <div className="row">
                {tab === 'Figure' && (
                  <label>
                    Format
                    <select value={f.format} onChange={(e) => update({ format: e.target.value })}>
                      <option>PDF</option>
                      <option>SVG</option>
                      <option>PNG</option>
                    </select>
                  </label>
                )}
                <label>
                  Layout
                  <select
                    defaultValue=""
                    onChange={(e) => {
                      const [width, height] = e.target.value.split(',').map(Number)
                      update({ width, height })
                    }}
                  >
                    <option value="" disabled>
                      Figure size
                    </option>
                    <option value="85,65">Journal · 85 mm</option>
                    <option value="178,120">Journal · 178 mm</option>
                    <option value="240,135">Slides · 16:9</option>
                    <option value="150,150">Square</option>
                  </select>
                </label>
                {tab === 'Figure' && f.format === 'PNG' && (
                  <label>
                    DPI
                    <select value={f.dpi} onChange={(e) => update({ dpi: +e.target.value })}>
                      <option>150</option>
                      <option>300</option>
                      <option>600</option>
                    </select>
                  </label>
                )}
              </div>
              <div className="row">
                {(['width', 'height', 'columns', 'fontSize', 'stroke'] as const).map((key, i) => (
                  <label key={key}>
                    {['Width (mm)', 'Height (mm)', 'Columns', 'Type (pt)', 'Stroke (pt)'][i]}
                    <NumberBox
                      label={key}
                      value={f[key]}
                      min={[60, 45, 1, 6, 0.2][i]}
                      max={[350, 350, 2, 18, 4][i]}
                      step={i > 2 ? 0.25 : 1}
                      change={(x) => update({ [key]: key === 'columns' ? Math.round(x) : x })}
                    />
                  </label>
                ))}
              </div>
              <div className="row">
                {(
                  ['grid', 'labels', 'legend', 'transparent', 'shared', 'mono', 'dark', 'inward'] as const
                ).map((k, i) => (
                  <label key={k} className="check">
                    <input type="checkbox" checked={f[k]} onChange={() => update({ [k]: !f[k] })} />
                    {
                      [
                        'Grid',
                        'Labels',
                        'Legend',
                        'Transparent',
                        'Shared ω',
                        'Monochrome',
                        'Dark',
                        'Inward ticks',
                      ][i]
                    }
                  </label>
                ))}
              </div>
            </div>
            <div className="preview">
              <Figure f={f} p={p} svg={svg} />
            </div>
          </div>
        </>
      )}
      {invalid && tab !== 'Experiment' && <p>Wait for a valid calculation before exporting.</p>}
      {error && <p className="err">{error}</p>}
      <div className="row end">
        <button disabled={busy || (invalid && tab !== 'Experiment')} className="primary" onClick={exportNow}>
          <Download />
          {busy
            ? 'Preparing…'
            : `Download ${tab === 'Figure' ? f.format : tab === 'Bundle' ? 'ZIP' : tab === 'Experiment' ? 'JSON' : measure ? 'spectrum' : format}`}
        </button>
      </div>
    </>
  )
}
export default function Transfer(props: Props) {
  return (
    <Modal
      title={{ import: 'Import data', share: 'Share experiment', export: 'Export' }[props.dialog]}
      close={props.close}
      wide={props.dialog === 'export'}
    >
      {props.dialog === 'import' ? (
        <Import {...props} />
      ) : props.dialog === 'share' ? (
        <Share s={props.s} />
      ) : props.p ? (
        <Export {...props} p={props.p} />
      ) : (
        <p>Load a model first.</p>
      )}
    </Modal>
  )
}
