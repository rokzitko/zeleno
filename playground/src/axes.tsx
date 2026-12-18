import { useState } from 'react'
import { RotateCcw } from 'lucide-react'
import { Modal } from './controls'
import { type Chart, type Pair, type ZoomAxis } from './model'
import { chartInfo, type Plots } from './plots'
import { limits } from './zoom'

export interface AxisSelection {
  c: Chart
  autoX: Pair
  autoY: Pair
}

type Draft = [string, string]
const display = (x: number) => String(+x.toPrecision(10))
const draft = (range: Pair): Draft => [display(range[0]), display(range[1])]

function readRange(text: Draft | undefined, original: Pair): Pair | undefined {
  if (!text) return
  // Keep the full precision of untouched endpoints, including Matsubara frequencies.
  const value = (i: 0 | 1) =>
    text[i] === display(original[i]) ? original[i] : text[i] === '' ? NaN : Number(text[i])
  return [value(0), value(1)]
}

function errorFor(pair?: Pair, [lo, hi]: Pair = [-Infinity, Infinity]) {
  if (!pair) return
  const [a, b] = pair
  if (!Number.isFinite(b - a) || b <= a) return 'Enter a minimum smaller than the maximum.'
  if (a < lo || b > hi) return `Use values between ${display(lo)} and ${display(hi)}.`
}

export function AxisSettings({
  selection,
  p,
  close,
}: {
  selection: AxisSelection
  p: Plots
  close: () => void
}) {
  const { c, autoX, autoY } = selection
  const [axis, setAxis] = useState<ZoomAxis>(p.zoomAxes?.[c] ?? 'x')
  const [x, setX] = useState(p.zoom[c] && draft(p.zoom[c]))
  const [y, setY] = useState(p.zoomY?.[c] && draft(p.zoomY[c]))
  const xd = readRange(x, p.zoom[c] ?? autoX)
  const yd = readRange(y, p.zoomY?.[c] ?? autoY)
  const xError = errorFor(xd, limits(c, p.m))
  const yError = errorFor(yd)
  const [title, quantity, coordinate] = chartInfo[c]
  return (
    <Modal title={`Axes · ${title}`} close={close}>
      <form
        className="axis-settings"
        onSubmit={(e) => {
          e.preventDefault()
          if (xError || yError) return
          p.setZoom?.(c, xd, yd, axis)
          close()
        }}
      >
        <div className="axis-heading">
          <strong>Zoom axis</strong>
          <div className="axis-options" role="group" aria-label="Zoom axis">
            {(['x', 'y', 'xy'] as const).map((a) => (
              <button type="button" key={a} aria-pressed={a === axis} onClick={() => setAxis(a)}>
                {a.toUpperCase()}
              </button>
            ))}
          </div>
        </div>
        <p>Drag to zoom in, or use the minus magnifier to zoom out. Shift-drag to pan in any direction.</p>
        {(['X', 'Y'] as const).map((label) => {
          const horizontal = label === 'X'
          const [current, update] = horizontal ? [x, setX] : [y, setY]
          const values = current ?? draft(horizontal ? autoX : autoY)
          const name = horizontal ? coordinate : c === 'plane' ? 'Im z' : quantity
          const error = horizontal ? xError : yError
          return (
            <section className="axis-range" key={label}>
              <div className="axis-heading">
                <strong>
                  {label} axis · {name}
                </strong>
                <button
                  className="text-button"
                  type="button"
                  disabled={!current}
                  onClick={() => update(undefined)}
                >
                  <RotateCcw /> Reset {label}
                </button>
              </div>
              <div className="numbers">
                {(['Minimum', 'Maximum'] as const).map((text, i) => (
                  <label key={text}>
                    {text}
                    <input
                      className="number"
                      type="number"
                      step="any"
                      required
                      aria-label={`${label} ${text.toLowerCase()}`}
                      aria-invalid={!!error}
                      value={values[i]}
                      onChange={(e) => {
                        const next: Draft = [...values]
                        next[i] = e.target.value
                        update(next)
                      }}
                    />
                  </label>
                ))}
              </div>
              {error && (
                <p className="err" role="alert">
                  {error}
                </p>
              )}
              {!horizontal && (
                <label className="check">
                  <input
                    type="checkbox"
                    checked={!y}
                    onChange={(e) => setY(e.target.checked ? undefined : draft(autoY))}
                  />
                  {c === 'plane' ? 'Scale Im z with the energy range' : 'Fit Y to visible data'}
                </label>
              )}
            </section>
          )
        })}
        <div className="row end">
          <button type="button" onClick={close}>
            Cancel
          </button>
          <button className="primary" type="submit" disabled={!!(xError || yError)}>
            Apply
          </button>
        </div>
      </form>
    </Modal>
  )
}
