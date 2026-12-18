import { useLayoutEffect, useRef, type RefObject } from 'react'
import {
  ArrowUpRight,
  ChartNoAxesCombined,
  CodeXml,
  Globe,
  Keyboard,
  MousePointer2,
  SlidersHorizontal,
  X,
} from 'lucide-react'

export function About({ ref }: { ref: RefObject<HTMLDialogElement | null> }) {
  return (
    <dialog ref={ref} className="modal about" aria-labelledby="about-title" closedby="any">
      <header>
        <img width={44} height={44} src={`${import.meta.env.BASE_URL}mark.svg`} alt="" />
        <div className="grow">
          <h2 id="about-title">About Zeleno</h2>
          <span>Green's Functions Playground</span>
        </div>
        <button className="icon" aria-label="Close dialog" onClick={() => ref.current?.close()}>
          <X />
        </button>
      </header>
      <p>
        Explore how poles and continua shape Green’s functions in frequency and time. The Zeleno C++ library
        runs in your browser using WebAssembly.
      </p>
      <a href="https://github.com/rokzitko/zeleno" target="_blank" rel="noopener noreferrer">
        <CodeXml />
        <span className="grow">
          <strong>Zeleno on GitHub</strong>
          <small>github.com/rokzitko/zeleno</small>
        </span>
        <ArrowUpRight />
      </a>
      <a href="https://auger.ijs.si/nano/" target="_blank" rel="noopener noreferrer">
        <Globe />
        <span className="grow">
          <strong>Rok Žitko’s home page</strong>
          <small>auger.ijs.si/nano/</small>
        </span>
        <ArrowUpRight />
      </a>
    </dialog>
  )
}

export function MouseHelp() {
  const heading = useRef<HTMLHeadingElement>(null)
  useLayoutEffect(() => heading.current?.focus({ preventScroll: true }), [])
  return (
    <main className="help-page" aria-labelledby="help-title">
      <div className="help-content">
        <header className="help-heading">
          <h1 id="help-title" ref={heading} tabIndex={-1}>
            Mouse &amp; keyboard
          </h1>
          <p>
            <kbd>?</kbd> Open help <kbd>Esc</kbd> Return
          </p>
        </header>
        <div className="help-grid">
          <section className="panel">
            <h2>
              <MousePointer2 /> Inside a plot
            </h2>
            <dl>
              <div>
                <dt>
                  <kbd>Shift</kbd> + drag
                </dt>
                <dd>Pan in any direction. Even if you grab a pole, only the view moves.</dd>
              </div>
              <div>
                <dt>Drag</dt>
                <dd>
                  Zoom in. Choose <b>X</b>, <b>Y</b> or <b>XY</b> in the axis menu for a horizontal, vertical
                  or rectangular selection.
                </dd>
              </div>
              <div>
                <dt>Double-click</dt>
                <dd>Reset both axes and turn Auto Y back on.</dd>
              </div>
              <div>
                <dt>Hover</dt>
                <dd>Read values at the pointer. Linked plots mark the same energy.</dd>
              </div>
              <div>
                <dt>Hover or focus</dt>
                <dd>See equations for plot titles, parameters and observables.</dd>
              </div>
            </dl>
          </section>
          <section className="panel">
            <h2>
              <ChartNoAxesCombined /> Axis scales
            </h2>
            <dl>
              <div>
                <dt>Drag the numbers</dt>
                <dd>Drag right on X or up on Y to zoom in. Drag left or down to zoom out.</dd>
              </div>
              <div>
                <dt>Wheel or trackpad</dt>
                <dd>Scroll over a scale to zoom at the pointer or inside the plot to scroll the page.</dd>
              </div>
              <div>
                <dt>Double-click a scale</dt>
                <dd>Reset just that axis.</dd>
              </div>
              <div>
                <dt>Axis menu</dt>
                <dd>Enter exact limits. The minus magnifier doubles the span of the selected axes.</dd>
              </div>
              <div>
                <dt>Auto Y</dt>
                <dd>
                  Fit Y to the visible data. Panning vertically turns Auto Y off. A horizontal pan keeps the
                  setting.
                </dd>
              </div>
            </dl>
          </section>
          <section className="panel">
            <h2>
              <SlidersHorizontal /> Editing a model
            </h2>
            <dl>
              <div>
                <dt>Drag a pole</dt>
                <dd>Drag an editable marker sideways for energy or up and down for weight.</dd>
              </div>
              <div>
                <dt>Edit knots</dt>
                <dd>
                  Drag a point or type energy and prefactor pairs. Choose <b>Apply table</b> to update the
                  continuum.
                </dd>
              </div>
              <div>
                <dt>Number fields</dt>
                <dd>
                  Type a value or use <kbd>↑</kbd> <kbd>↓</kbd> to step. Press <kbd>Enter</kbd> to leave an
                  editor field.
                </dd>
              </div>
              <div>
                <dt>Sliders</dt>
                <dd>
                  Use the arrow keys to adjust a focused slider. <kbd>Home</kbd> and <kbd>End</kbd> jump to
                  its limits.
                </dd>
              </div>
              <div>
                <dt>Import</dt>
                <dd>Drop a file or paste a table in the Import dialog.</dd>
              </div>
            </dl>
          </section>
          <section className="panel">
            <h2>
              <Keyboard /> Keyboard shortcuts
            </h2>
            <dl>
              <div>
                <dt>
                  <kbd>Ctrl</kbd> + <kbd>Z</kbd>
                </dt>
                <dd>Undo an edit.</dd>
              </div>
              <div>
                <dt>
                  <kbd>Ctrl</kbd> + <kbd>Shift</kbd> + <kbd>Z</kbd>
                </dt>
                <dd>Redo an edit.</dd>
              </div>
              <div>
                <dt>
                  <kbd>Tab</kbd> / <kbd>Shift</kbd> + <kbd>Tab</kbd>
                </dt>
                <dd>Move focus forward or backward.</dd>
              </div>
              <div>
                <dt>
                  <kbd>Enter</kbd> / <kbd>Space</kbd>
                </dt>
                <dd>
                  Activate a button. Use <kbd>Space</kbd> to toggle a switch.
                </dd>
              </div>
              <div>
                <dt>
                  <kbd>←</kbd> <kbd>→</kbd>
                </dt>
                <dd>
                  Move between example tabs. <kbd>Home</kbd> and <kbd>End</kbd> select the first and last
                  tabs.
                </dd>
              </div>
              <div>
                <dt>
                  <kbd>Esc</kbd>
                </dt>
                <dd>Close a tooltip, dialog, enlarged plot or help page.</dd>
              </div>
            </dl>
            <p>
              On a Mac, use <kbd>⌘</kbd> in place of <kbd>Ctrl</kbd> for undo and redo.
            </p>
          </section>
        </div>
      </div>
    </main>
  )
}
