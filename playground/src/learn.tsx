import { useState } from 'react'
import { ArrowRight, CircleCheck, Lightbulb, RotateCcw, TriangleAlert } from 'lucide-react'
import type { Result } from './engine'
import { type Chart, type Model, type Session, fmt, grid, pole } from './model'
import { type Example, preset } from './presets'
import { Plot, chartsFor, chartInfo, type Plots } from './plots'
import { Slider, type Edit } from './controls'
import { Term, momentInfo, occupationInfo } from './definitions'

export function Diagnostics({ m, v }: { m: Model; v: Result }) {
  const [m0, m1, m2] = v.moments
  const checks = [
    {
      test: 'Unit spectral weight',
      value: fmt(m0, 7),
      ok: Math.abs(m0 - 1) < 1e-5,
      note: 'A canonical per-spin fermion has M₀ = 1. Check the finite energy window before rescaling.',
    },
    {
      test: 'Sampled damping of G',
      value: '−Im G ≥ 0',
      ok:
        v.fields.real.some((r) => Number.isFinite(r[2])) &&
        !v.fields.real.some((r) => r[2] > 1e-10 || (m.eta !== 0 && !Number.isFinite(r[2]))),
      note: 'Sign check on finite retarded samples. Singularities at η → 0⁺ are omitted. A pass cannot exclude narrower features.',
    },
    {
      test: 'Moment inequality',
      value: 'M₀ M₂ ≥ M₁²',
      ok: m0 * m2 >= m1 * m1 - 1e-10,
      note: 'A positive measure has nonnegative variance.',
    },
    ...Object.entries(v.checks)
      .filter(([, c]) => c)
      .map(([name, c]) => ({
        test: `Pick · ${name === 'g' ? 'G' : name === 'sigma' ? 'Σ' : name === 'delta' ? 'Δ' : 'import'}`,
        value: `λmin ${fmt(c!.min, 4)}`,
        ok: c!.status === 2 ? null : c!.status === 0,
        note: 'Minimum Pick eigenvalue on up to 12 positive imaginary frequencies. This necessary test does not prove a causal continuation.',
      })),
    ...(m.mode !== 'raw'
      ? [
          {
            test: 'Half-filled Hubbard test',
            value: `${fmt(v.massS, 5)} vs ${fmt(m.u ** 2 / 4, 5)}`,
            ok: Math.abs(v.massS - m.u ** 2 / 4) < 0.0001,
            note: `Dynamic Σ mass compared with U²/4, assuming particle-hole symmetry and U = ${m.u}. This assumption is model-specific.`,
          },
        ]
      : []),
  ]
  return (
    <section className="panel">
      <h3>Consistency checks</h3>
      {checks.map((x) => (
        <details key={x.test} className="check-result">
          <summary>
            {x.ok === null ? '?' : x.ok ? <CircleCheck /> : <TriangleAlert className="warn" />}
            {x.test}
            <code>{x.value}</code>
          </summary>
          <p>{x.note}</p>
        </details>
      ))}
      <p>
        Moments of G:{' '}
        {[m0, m1, m2].map((value, k) => (
          <span key={k}>
            <Term info={momentInfo(k)}>{['M₀', 'M₁', 'M₂'][k]}</Term> = {fmt(value, 7)}
            {k < 2 ? ', ' : '.'}
          </span>
        ))}
      </p>
      {v.variance !== undefined && (
        <p>
          Lattice: mean {fmt(v.latticeMean!, 6)}, variance {fmt(v.variance, 6)}.
        </p>
      )}
      {v.poles.some(([, w]) => w !== 0) && (
        <details>
          <summary>Discrete states of G</summary>
          <table>
            <thead>
              <tr>
                <th>Energy</th>
                <th>Residue</th>
              </tr>
            </thead>
            <tbody>
              {v.poles.map(
                ([x, w], i) =>
                  w !== 0 && (
                    <tr key={i}>
                      <td>{fmt(x, 8)}</td>
                      <td>{fmt(w, 8)}</td>
                    </tr>
                  ),
              )}
            </tbody>
          </table>
          {v.zeros.length > 0 && <p>Real zeros: {v.zeros.map((x) => fmt(x, 8)).join(', ')}.</p>}
        </details>
      )}
      {v.notes.map((note) => (
        <p key={note}>{note}</p>
      ))}
      <details>
        <summary>Reading the plots</summary>
        <p>
          Aη = −Im G(ω + iη)/π. Stem heights use relative pole weights on a separate scale. The phase map uses
          hue for arg F, brightness for |F| and contours at powers of two. For G, dark circles mark poles and
          white circles mark real zeros found for positive discrete spectra. The dashed line marks Im z = η.
          Small white dots mark Matsubara samples.
        </p>
        <p>
          The phase map samples a 256-cell approximation per continuum. Values close to the axis are for
          orientation. On the complex plane, Auto Y follows the model’s energy range.
        </p>
        <p>
          Drag the numbers below a plot to rescale X, or those on the left to rescale Y. Drag right or up to
          zoom in, left or down to zoom out. Scroll over either scale to zoom at the pointer. Double-click a
          scale to reset that axis, or inside the plot to reset both. Adjusting Y turns off Auto Y.
        </p>
        <p>
          Open the axis menu beside the minus magnifier to set numeric limits or choose X, Y or XY for drag
          zoom. The magnifier widens the selected range. Hold Shift and drag inside a plot to pan in any
          direction, even when starting on a pole.
        </p>
      </details>
      <p>
        Energy in {m.unit}. β in inverse energy. η affects the retarded display. The input spectrum is held
        fixed when β changes.
      </p>
    </section>
  )
}
function Slopes({ v }: { v: Result }) {
  const [a, b] = v.extended.resolution ?? v.fields.resolution
  const slope = (i: number) =>
    a && b && a[i] > 0 && b[i] > 0 ? fmt(Math.log(b[i] / a[i]) / Math.log(b[0] / a[0])) : '—'
  return (
    <span className="slopes">
      Log–log slopes at h ≈ {a ? fmt(a[0]) : '—'}: <b>Aη {slope(1)}</b>
      {v.text.raw && <b>W {slope(2)}</b>}
    </span>
  )
}
function Accounting({ m, v }: Plots) {
  return (
    <section className="panel">
      <h3>{m.mode === 'raw' ? 'Spectral weight' : 'Dynamic inputs'}</h3>
      <table>
        <thead>
          <tr>
            <th>Component</th>
            <th>
              <Term info={momentInfo(0)}>M₀</Term>
            </th>
            <th>
              <Term info={momentInfo(1)}>M₁</Term>
            </th>
            <th>
              <Term info={occupationInfo(m.beta, m.mode !== 'raw')}>{m.mode === 'raw' ? 'n' : '∫ f dρ'}</Term>
            </th>
          </tr>
        </thead>
        <tbody>
          {v.stats.map((s, i) => (
            <tr key={i}>
              <td>
                {s.name} {s.index + 1}
              </td>
              <td>{fmt(s.mass, 6)}</td>
              <td>{fmt(s.first, 6)}</td>
              <td>{fmt(s.occupied, 6)}</td>
            </tr>
          ))}
        </tbody>
        {m.mode === 'raw' && (
          <tfoot>
            <tr>
              <th>Total</th>
              <td>{fmt(v.moments[0], 6)}</td>
              <td>{fmt(v.moments[1], 6)}</td>
              <td>{fmt(v.occupation, 6)}</td>
            </tr>
          </tfoot>
        )}
      </table>
      <p>
        Each pole contributes its integrated residue. A band contributes the integral of its interpolated
        density including edge factors.
      </p>
    </section>
  )
}

export function Analysis({
  p,
  edit,
  extra,
  choose,
  options,
  setOptions,
}: {
  p: Plots
  edit: Edit
  extra: Chart
  choose: (c: Chart) => void
  options: Session['analysis']
  setOptions: (a: Session['analysis']) => void
}) {
  const { m, v } = p
  const state = options ?? { kind: 'iw', frac: 0.1, damped: false, partial: false, correct: false }
  const { kind, frac, damped, partial, correct } = state
  const setKind = (kind: typeof state.kind) => setOptions({ ...state, kind })
  const setFrac = (frac: number) => setOptions({ ...state, frac })
  const i = Math.round((v.fields[kind].length - 1) * frac)
  const point = v.fields[kind][i][0]
  const setDamped = (damped: boolean) => setOptions({ ...state, damped })
  const setPartial = (partial: boolean) => setOptions({ ...state, partial })
  const setCorrect = (correct: boolean) => setOptions({ ...state, correct })
  return (
    <div className="analysis">
      <div className="panel analysis-tools">
        <select aria-label="Analysis chart" value={extra} onChange={(e) => choose(e.target.value as Chart)}>
          {chartsFor(m.mode)
            .filter((c) => c !== 'plane')
            .map((k) => (
              <option key={k} value={k}>
                {chartInfo[k][0]}
              </option>
            ))}
        </select>
        {extra === 'time' &&
          (v.text.raw ? (
            <label className="check">
              <input type="checkbox" checked={damped} onChange={() => setDamped(!damped)} /> Show exp(−ηt)
              damping
            </label>
          ) : (
            <span>Finite-window transform · η = {m.eta || '0⁺'}</span>
          ))}
        {extra === 'resolution' && (
          <>
            <Slider
              label="Probe"
              value={m.probe}
              min={-m.range}
              max={m.range}
              change={(probe) => edit({ probe }, 'probe')}
            />
            <Slopes v={v} />
          </>
        )}
        {extra === 'tail' && (
          <label>
            Subtract moments{' '}
            <select
              aria-label="Subtract moments"
              value={m.order}
              onChange={(e) => edit({ order: +e.target.value })}
            >
              <option value={0}>None</option>
              <option value={1}>M₀</option>
              <option value={2}>M₀ and M₁</option>
            </select>
          </label>
        )}
        {extra === 'tau' && (
          <>
            <label className="check">
              <input type="checkbox" checked={partial} onChange={() => setPartial(!partial)} /> Partial sum
            </label>
            <label className="check">
              <input type="checkbox" checked={correct} onChange={() => setCorrect(!correct)} /> Correct 1/z
              tail
            </label>
          </>
        )}
        {m.mode !== 'raw' && !m.iterations && (
          <Slider
            sym="U"
            label="Moment test"
            value={m.u}
            min={0}
            max={8}
            change={(u) => edit({ u, iterations: 0 }, 'u')}
          />
        )}
      </div>
      <div className="analysis-grid">
        <Plot c={extra} p={{ ...p, damped, showPartial: partial, tailCorrect: correct }} />
        <Plot c="kernel" p={{ ...p, kernel: { kind, point } }} />
        <div className="panel kernels">
          <strong>Probe energy contributions</strong>
          <select value={kind} aria-label="Kernel" onChange={(e) => setKind(e.target.value as typeof kind)}>
            <option value="iw">−Im G(iωₙ)</option>
            <option value="tau">−G(τ)</option>
            <option value="real">Re G(ω+iη)</option>
          </select>
          <input
            type="range"
            min={0}
            max={1}
            step={0.001}
            value={frac}
            onChange={(e) => setFrac(+e.target.value)}
            aria-label="Probe coordinate"
          />
          <code>
            {kind === 'iw' ? (
              <>
                ω<sub>n</sub>
              </>
            ) : (
              chartInfo[kind][2]
            )}{' '}
            = {fmt(point, 5)}
          </code>
          <p>
            Product uses the displayed {m.eta ? 'Aη' : 'continuum'} for illustration. Exact lines contribute
            their residue multiplied by K at the line energy.
          </p>
        </div>
        <Accounting {...p} />
        <Diagnostics {...p} />
      </div>
    </div>
  )
}

interface Lesson {
  title: string
  example: Example
  question: string
  how: string
  answer: string
  charts: Chart[]
}
export const lessons: Lesson[] = [
  {
    title: 'One G, two explanations',
    example: 'share',
    question: 'Can you distinguish a Hubbard atom from a noninteracting dimer using only G?',
    how: 'Move the interaction share λ from 0 to 1. Watch the bath and self-energy exchange a pole.',
    answer:
      'With Δ = (1−λ)/z and Σ = λ/z, G = z/(z²−1) for every λ. A Bethe lattice would instead require Σ = 1/z − t²G, which has negative residues at ±1. The endpoints have different double occupancy; the intermediate splits are formal.',
    charts: ['density', 'real', 'delta', 'sigma'],
  },
  {
    title: 'Pole or peak?',
    example: 'saddle',
    question: 'Does a divergence always contain a finite weight at a single point?',
    how: 'Compare the log peak with a pole at zero. Read the log–log slope as the window shrinks.',
    answer:
      'A delta line gives height proportional to 1/η and nonzero limiting W(h). The logarithmic peak has W(h) = h[1 + log(1/h)] for unit half-width and 0 < h ≤ 1. Its weight vanishes. W uses a half-open interval.',
    charts: ['density', 'resolution'],
  },
  {
    title: 'Coherence in real time',
    example: 'atom',
    question: 'Why does a broadened spectrum appear to lose coherence?',
    how: 'Change η and compare the dashed, damped signal with the original. Add a continuum to see genuine dephasing.',
    answer:
      'Here Gᴿ(t) = −i cos(t) for t > 0. Lorentzian display broadening multiplies it by exp(−ηt). Exact discrete levels never decay. The plotted initial value is the right limit.',
    charts: ['density', 'time'],
  },
  {
    title: 'Follow the zeros',
    example: 'atom',
    question: 'Where does a zero move when one of the two pole weights shrinks?',
    how: 'Drag a colored pole in the spectrum. Inspect the zero on the complex plane. Switch between G and 1/G.',
    answer:
      'For positive discrete weights, G′(x) = −Σⱼ wⱼ/(x−Eⱼ)² < 0 between poles. Every adjacent pair brackets one zero. As a residue goes to zero its pole and a nearby zero cancel.',
    charts: ['density', 'plane'],
  },
  {
    title: 'Where did the weight go?',
    example: 'mixed',
    question: 'What is missing if only the continuum is integrated?',
    how: 'Disable each pole and track the occupation, integrated jumps and sum rule.',
    answer:
      'The triangle carries half the total weight. The two poles add 0.2 and 0.3. As T approaches zero the occupied weight approaches 0.25 + 0.2 = 0.45 per spin.',
    charts: ['density', 'cumulative'],
  },
  {
    title: 'Moments at infinity',
    example: 'atom',
    question: 'Can increasing the cutoff recover G(0⁺) in a symmetric Matsubara sum?',
    how: 'Change the number of frequencies and toggle the tail correction. Subtract successive moments in the frequency plot.',
    answer:
      'At the jump the uncorrected sum returns the average of the two limits. Subtracting M₀/z and restoring its analytic transform gives the right limit. Multiplying the residual by zᴷ⁺¹ exposes Mₖ.',
    charts: ['tail', 'tau'],
  },
  {
    title: 'Causality & dispersion',
    example: 'level',
    question: 'Can adding a distant peak change the real part near zero?',
    how: 'Add a pole at high energy. Hover over the real-frequency plot to see the dispersive kernel. Try a negative weight with unrestricted editing.',
    answer:
      'A line of weight W at E changes G by W/(z−E) at every frequency. Negative spectral mass can violate the Pick test even when the displayed spectrum looks plausible. The kernel shown uses finite η.',
    charts: ['density', 'real'],
  },
  {
    title: 'The disappearing bath',
    example: 'square',
    question: 'What happens to the effective bath where the square-lattice DOS diverges?',
    how: 'Reduce η, compare Im Δ with the local spectrum, then switch to Bethe. Keep Σ empty.',
    answer:
      'For the square lattice, −Im Δ = πρ₀/|G|² in the zero-resolution limit. The logarithm in G wins, so damping goes to zero. On Bethe, Δ = t²G instead.',
    charts: ['density', 'delta', 'dos', 'real'],
  },
]
export function Explore({
  p,
  lesson,
  change,
  edit,
  correct,
  toggle,
}: {
  p: Plots
  lesson: number
  change: (n: number, m: Model) => void
  edit: Edit
  correct: boolean
  toggle: () => void
}) {
  const l = lessons[lesson]
  const [show, setShow] = useState(false)
  const load = (i: number) => {
    setShow(false)
    change(i, preset(lessons[i].example))
  }
  return (
    <div className="explore">
      <div className="panel task">
        <div className="row">
          <Lightbulb />
          <select aria-label="Experiment" value={lesson} onChange={(e) => load(+e.target.value)}>
            {lessons.map((s, i) => (
              <option key={i} value={i}>
                {i + 1} / 8 · {s.title}
              </option>
            ))}
          </select>
          <div className="spacer" />
          <button className="icon" title="Reset experiment" onClick={() => load(lesson)}>
            <RotateCcw />
          </button>
          <button onClick={() => load((lesson + 1) % lessons.length)}>
            Next <ArrowRight />
          </button>
        </div>
        <h2>{l.question}</h2>
        <p>{l.how}</p>
        {lesson === 1 && (
          <div className="row">
            <button
              onClick={() => change(1, { ...preset('level'), raw: [pole(0, 1)], range: 1.5, eta: 0.03 })}
            >
              Pole at zero
            </button>
            <button onClick={() => load(1)}>Log peak</button>
            <Slopes v={p.v} />
          </div>
        )}
        {lesson === 5 && (
          <div className="row">
            <button onClick={toggle} aria-pressed={correct}>
              Correct 1/z tail
            </button>
            <select
              aria-label="Moment order"
              value={p.m.order}
              onChange={(e) => edit({ order: +e.target.value })}
            >
              {grid(0, 2, 3).map((i) => (
                <option key={i} value={i}>
                  Expose M{i}
                </option>
              ))}
            </select>
          </div>
        )}
        <button className="text-button" onClick={() => setShow(!show)}>
          {show ? 'Hide explanation' : 'Reveal explanation'} <ArrowRight />
        </button>
        {show && <div className="answer">{l.answer}</div>}
      </div>
      <div className="analysis-grid">
        {l.charts.map((c) => (
          <Plot key={c} c={c} p={{ ...p, damped: true, showPartial: true, tailCorrect: correct }} />
        ))}
        {lesson === 4 && <Accounting {...p} />}
        {lesson === 6 && <Diagnostics m={p.m} v={p.v} />}
      </div>
    </div>
  )
}
