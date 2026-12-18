# Zeleno · Green's Functions Playground

An interactive, browser-local workbench for scalar fermionic Green’s functions. A Web Worker runs the [Zeleno C++ library](../include/zeleno/) compiled to WebAssembly. React draws the controls, SVG curves and phase map. No application server or Python installation is needed to use it.

## Local review

Use Node.js 22.12 or newer and npm. From the repository root:

```sh
cd playground
npm ci
npm run dev
```

Open the loopback address printed by Vite (normally `http://127.0.0.1:5173/`). Serve the page over HTTP: module workers and font loading require a web origin. The generated numerical module and preset tables are included in this directory.

**Choose an example** opens on the active model’s tab: **Raw**, **Single impurity** or **DMFT**. Browse the tabs without changing the model. Selecting an example loads its editor and parameters.

Open **Mouse & keyboard** from the plot toolbar, press **?** outside an input or dialog, or visit `?help` for a quick reference. **Esc** returns to the current workspace, including an open Explore lesson or enlarged plot.

Try these checks:

1. **Raw** opens the half-filled Hubbard atom. Save a snapshot, change `U` or drag a pole. The six-panel overview includes real time beside the complex plane. Hover over a chart title, parameter or observable, or focus it with Tab, to see its definition.
2. Select **Poles & continuum** from the example menu. Edit the three knots, disable a pole, then open **Analysis** for the weight and occupation of each component. The component name opens extra controls such as reflection and interpolation.
3. In **Single impurity**, switch between the self-energy and bath editors. Choose **Same G, different physics** and move λ. Check how the two inputs change while G stays fixed.
4. In **DMFT**, choose a lattice. On Bethe, open **Live FK solver**, select a metallic or insulating seed and step or run the iteration. **Freeze bath** transfers the frequency-dependent bath to the impurity editor. A snapshot before the transfer provides a reference.
5. **Explore** opens a separate page at `?explore` with eight guided experiments. Make a prediction before revealing each explanation. **Back to playground** restores the model, snapshots and undo history in the same tab. Save an experiment before reloading or closing the page.

**Shift-drag** inside a plot to pan in any direction, including when you start on an editable pole. The view follows the pointer up to the sampling limits. Horizontal panning preserves the Auto Y setting. Panning vertically turns Auto Y off.

Drag the **bottom scale** horizontally to rescale X or the **left scale** vertically to rescale Y. Drag right or up to zoom in, left or down to zoom out. Dragging keeps zero fixed when visible and otherwise scales around the midpoint. Use the mouse wheel or scroll on a trackpad over a scale to zoom around the pointer. Double-click a scale to reset just that axis.

Open **X ▾** next to the minus magnifier on any plot. Choose **X**, **Y** or **XY** for horizontal, vertical or rectangular zoom, then click **Apply**. Drag inside the plot to zoom in. The **Zoom out** magnifier doubles the selected span, including from the starting view. Each plot keeps its own settings.

Use **Auto Y** in a plot’s header to hold the current vertical scale or refit it to the visible data. The switch leaves X and the other plots unchanged. On the complex plane, Auto Y scales Im z with the model’s energy range.

The axis menu lets you enter minimum and maximum values or reset each axis separately. Setting a Y range manually turns Auto Y off. **Reset zoom** and double-clicking inside the plot restore both ranges and turn Auto Y back on. Links, experiment files and exported figures retain the chosen ranges.

For the retarded limit `η → 0⁺`, enter **0** in **Broadening** or move the slider fully left. This uses the real-axis boundary value. The spectrum shows the continuum and separate stems for known poles. A divergent point has no finite plotted value. The sampled tables omit these points; use a native spectrum or the experiment JSON to save exact poles.

The editor accepts signed weights under **Advanced settings → Unrestricted editing**. Inspect the numerical diagnostics after such edits. The energy-unit field changes labels; it does not convert values.

## Model and conventions

The scalar spectral representation uses

```text
G(z) = ∫ dρ(E)/(z − E)                 Aη(ω) = −Im G(ω + iη)/π
Mₖ   = ∫ Eᵏ dρ(E)                      ωₙ = (2n+1)π/β
G(τ) = −∫ exp(−τE)/(1+exp(−βE)) dρ(E)   0 ≤ τ ≤ β
Gᴿ(t) = −i ∫ exp(−itE) dρ(E)            t ≥ 0 (right limit)
```

In Raw mode energies are relative to the chemical potential. The moments integrate the entire spectral measure without a Fermi factor. For a fixed spectrum they are independent of temperature. Occupation per spin is the finite-temperature quantity `n = ∫ dρ(E)/(exp(βE) + 1) = −G(β⁻)`; the endpoint sum is `−M₀`. Poles carry **integrated residues**. Stems use a separate relative scale when plotted alongside a nonzero curve. Analytic shape controls give the total weight, split equally between reflected copies. A custom table gives a finite prefactor, with the same scale applied to each copy.

For a band `[a,b]`, the interpolated prefactor multiplies

```text
(E−a)^p (b−E)^q log[(b−a)/(E−a)]^l log[(b−a)/(b−E)]^r .
```

Use separate bands for gaps or interior singularities. The usual logarithm orders are 0, 1 and 2. Zeleno also supports its [special inverse-log threshold](../docs/api.md) with power −1 and log order −2. The Gaussian and Lorentzian templates are normalized after truncation at 7 standard deviations and 100 half-widths respectively. The spin-averaged Shiba example retains a finite part of a wide-band spectrum and has nonunit weight.

For **Single impurity**, `G⁻¹ = z + μ − εd − Δ(z) − Σ(z)`. The real static term `Σ∞` is separate from the dynamic measure. The plots of the retarded function evaluate Dyson’s equation directly. For regular positive inputs, an adaptive Zeleno decomposition supplies bound states and a continuum for thermal and time integrals. Check convergence of very sharp features and states close to a band edge.

For **DMFT**, the model evaluates the lattice update for a supplied self-energy:

```text
q = z + μ − Σ(z)                         G = ∫ dρ₀(E)/(q − E)
Δ = q − ⟨E⟩₀ − 1/G                        G₀⁻¹ = 1/G + Σ
```

The lattice DOS is normalized in the integral. The scale is the half-bandwidth for compact built-ins, and the standard deviation for the infinite-dimensional hypercubic Gaussian (truncated at 8σ). The triangular band spans `[-6t,3t]`. A custom DOS initially uses the supplied energy grid. With **Match second central moment** the scale is the target standard deviation for every lattice. Native DOS exports include this rescaling. Bethe and chain use analytic transforms; the other built-ins use tabulated densities.

On Bethe, `t² = D²/4` and `Δ=t²G`. The live, half-filled Falicov–Kimball iteration uses the centered convention `μ=Σ∞=0` and mixes `Σ` with `U²/[4(z−t²G)]`. Each step is replayed from the selected seed, including on the real axis. Run stops when the maximum unmixed update over the model’s positive Matsubara grid falls below `10⁻⁸`, or after 400 steps. Zooming out leaves this convergence test unchanged. Check the real axis separately, especially near the transition. Reset returns to the editor seed; undo restores previous edits.

The two **Hubbard** DMFT examples are offline, zero-temperature, half-filled paramagnetic Bethe **iterated perturbation theory (IPT)** calculations. The generator convolves the positive-frequency Weiss spectrum three times, handles a possible zero-frequency pole separately, and checks convergence and the `U²/4` self-energy mass. The metallic example has `U/D=1.5`; the insulator has `U/D=4`. Changing β changes thermal sampling of the fixed spectrum. Starting the live solver switches to the Falicov–Kimball model.

## Numerical scope

- Wider energy plots add samples outside the original frequency window `[-R,R]` while retaining the central grid. Wider complex-plane plots recompute the raster. The model parameters, moments and thermal sums are independent of zoom. Very wide windows can underresolve features outside the initial grid.
- For interactive performance, Matsubara and tail plots show up to 4,096 positive frequencies, real time extends from zero to 16 times the original upper limit, and imaginary time extends to ±16β. The latter uses `G(τ+β) = −G(τ)` with a break at each jump. Resolution scaling accepts `log₁₀(h/R)` from −10 to 6.
- Zeleno computes moments and band weights with the factored measures. Resolution scaling shows the height at `η=h` and, when a spectral measure is available, the weight of `[E−h,E+h)`. Slopes use the two smallest positive points. The kernel product uses the displayed density for illustration. The kernel tooltip follows the selected probe.
- Dense tables with nonanalytic factors use 1,536 cosine-spaced cells per band for frequency plots. At positive η the density in each cell is constant with the integrated Zeleno weight. At η = 0 the principal-value quadrature subtracts the local density, restores its analytic logarithmic integral, and evaluates the imaginary part from the unbroadened density. The native transform handles points near physical edges. The phase map uses a faster 256-cell midpoint approximation and conjugate symmetry. The nearest pixel is an estimate, particularly close to the real axis. Poles remain discrete. The real-zero search applies to positive discrete spectra of at most 200 lines.
- When a spectral reconstruction is unavailable (including most DMFT and frozen baths), `G(τ)` uses a Matsubara sum with three analytic moment terms. A cutoff check compares it with half the frequencies. Real time then integrates the model’s energy window `[-R,R]`; cumulative weight starts at the lower end of the sampled energy grid. Both use broadened samples at positive η and midpoint quadrature at zero. For a static self-energy, the zero-width calculation uses integrated lattice DOS weights. Check the window and resolution: narrow peaks or unresolved bound states may be missed.
- Pick matrices use up to 12 positive imaginary frequencies. The sampled positivity and Pick checks are necessary conditions. Narrow features can escape a finite grid. Signed inputs can invalidate a thermal interpretation.
- **Freeze bath** retains the original lattice evaluator, including the iteration count. It avoids resampling a broadened plot. Additional bath or self-energy components are additive. Remove a frozen term in the editor to replace it.

## Data, privacy and figures

Drag a file into **Import**, choose a file or paste text. Tables accept whitespace, commas or semicolons, `#` comments and a header. Use increasing coordinates for continua and comparison data. Supply `(E, ρ)`, `(E, W)` for poles, or `(E, Im F)` for a signed imaginary part converted via `−Im F/π`. Complex comparisons take `(coordinate, Re, Im)`; a time-domain imaginary part is optional for `G(τ)`. Comparison overlays perform no analytic continuation. Native scalar `zeleno-spectrum-v1/v2` files preserve poles, bands, windows and edge factors. Native fermion tables carry the domain and β or η.

All calculations, imports and exports run in the browser. **Share** compresses versioned JSON into the URL fragment. Anyone who receives the link can recover the data. The browser does not send the fragment in the HTTP request, but links may be stored in history or synced. Embedding imported tables and pole files requires confirmation. Large experiments use JSON instead. The active model, up to eight snapshots, view and zoom ranges are saved. Reloading a bare URL starts a fresh experiment.

**Export** provides DAT, CSV, TSV, native spectra and sampled tables, portable JSON, and figures with up to six panels. Tables include the full sampled grid, including extra evaluations for wider plots. Imaginary-time tables use the fundamental interval `[0,β]`. Figures default to **PDF**. PDF and SVG curves are vector graphics; the phase image is rasterized. PNG includes physical resolution metadata. Adjust dimensions and type size in the preview for crowded layouts. The ZIP bundle includes a PDF, the experiment, active numerical tables, available native inputs and `reproduce.py`. Run that script in the extracted directory with NumPy and the [Zeleno Python bindings](../README.md) installed. It compares the retarded trace on the exported grid. For frozen terms it reads the complex traces. Native integrations can differ from the cell approximation used for dense singular bands.

## Build, test and regenerate

From `playground/`:

```sh
npm test
npm run build
npx playwright install chromium --only-shell
npm run test:browser
npm run preview
```

The browser suite serves `dist/` at `http://127.0.0.1:4217/nano/` and tests the production worker, experiments, edits, file round trips and downloads in Chromium. Stop any other Vite preview for this directory before running it. Run `npm run build` again after changes.

To regenerate the self-contained ES module after changing the C++ headers or bridge, activate Emscripten (tested with 4.0.23) and run `npm run wasm`. Set `EMXX` to the path to `em++` if needed. To regenerate `src/presets.json`, run `python3 -B generators/presets.py` with NumPy 2 and SciPy installed. Both generated files are inputs to the application build.

For static hosting after local review, publish the **contents** of `dist/` together under the approved directory, preserving relative paths and serving `index.html` at a trailing-slash URL. The worker embeds WebAssembly, so a separate `.wasm` MIME mapping is unnecessary. The host must allow same-origin scripts and module workers, WebAssembly compilation and local font loading. Keep the matching source available with the release. There is no deployment step in the build.

Zeleno and the playground are [GPL-3.0-or-later](../LICENSE). The build includes the GPL, third-party notices and the SIL Open Font License for Manrope and IBM Plex Mono. The embedded plot font is a subset of DejaVu Sans; see [plot-LICENSE.txt](public/plot-LICENSE.txt).
