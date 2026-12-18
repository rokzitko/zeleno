import { type RefObject } from 'react'
import { type Chart, type Pair } from './model'
import { chartInfo, colorPlane, Graph, normal, type Plots } from './plots'

export const initialFigure = {
  ...normal,
  width: 178,
  height: 120,
  columns: 2,
  dpi: 300,
  shared: false,
  dark: false,
  fontSize: 9,
  stroke: 1.25,
  format: 'PDF',
  selected: ['density', 'real', 'iw', 'tau'] as Chart[],
}
export type FigureSpec = typeof initialFigure
const pt = 72 / 25.4
export function Figure({ p, f, svg }: { p: Plots; f: FigureSpec; svg: RefObject<SVGSVGElement | null> }) {
  const W = f.width * pt,
    H = f.height * pt,
    cols = Math.min(f.selected.length, f.columns)
  const w = W / cols,
    h = H / Math.ceil(f.selected.length / cols)
  const opts = { ...p, dark: f.dark, hover: undefined }
  const range: Pair = p.zoom.density ?? [-p.m.range, p.m.range]
  return (
    <svg ref={svg} xmlns="http://www.w3.org/2000/svg" width={W} height={H} viewBox={`0 0 ${W} ${H}`}>
      {!f.transparent && <rect width={W} height={H} fill={f.dark ? '#17272a' : 'white'} />}
      {f.selected.map((c, i) => (
        <g key={c} transform={`translate(${w * (i % cols)}, ${h * Math.floor(i / cols)})`}>
          <Graph
            c={c}
            width={w}
            height={h}
            paper
            p={opts}
            appearance={f}
            domain={
              f.shared && ['density', 'real', 'sigma', 'delta', 'weiss', 'dos'].includes(c)
                ? range
                : undefined
            }
            letter={f.selected.length > 1 ? `(${String.fromCharCode(i + 97)})` : ''}
          />
        </g>
      ))}
    </svg>
  )
}

let encodedFont: Promise<string> | undefined
function loadFont() {
  return (encodedFont ??= fetch(`${import.meta.env.BASE_URL}plot.ttf`).then(async (r) => {
    if (!r.ok) throw new Error('Could not load the plot typeface.')
    const bytes = new Uint8Array(await r.arrayBuffer())
    let text = ''
    for (let i = 0; i < bytes.length; i += 8192) text += String.fromCharCode(...bytes.slice(i, i + 8192))
    return btoa(text)
  }))
}
async function detailedPlane(p: Plots, width: number) {
  const worker = new Worker(new URL('./worker.ts', import.meta.url), { type: 'module' })
  try {
    const field = await new Promise<NonNullable<Plots['v']['plane']>>((resolve, reject) => {
      worker.onmessage = ({ data }) =>
        data.error ? reject(new Error(data.error)) : resolve(data.result.plane)
      worker.onerror = (e) => reject(new Error(e.message))
      worker.postMessage({
        id: 0,
        model: p.m,
        plane: p.plane,
        snapshots: [],
        detail: false,
        width,
        zoom: { plane: p.zoom.plane },
        imagDomain: p.zoomY?.plane,
      })
    })
    return colorPlane(field)
  } finally {
    worker.terminate()
  }
}
export async function renderFigure(svg: SVGSVGElement, f: FigureSpec, p: Plots, format = f.format) {
  const copy = svg.cloneNode(true) as SVGSVGElement
  const font = await loadFont()
  copy.querySelectorAll('svg').forEach((el) => {
    el.removeAttribute('class')
  })
  const imageLayer = copy.querySelector('image')
  if (imageLayer) {
    const pixels = Math.round((f.width * f.dpi) / (25.4 * Math.min(f.selected.length, f.columns)))
    const width = Math.min(p.m.iterations ? 900 : 1800, Math.max(800, pixels))
    imageLayer.setAttribute('href', await detailedPlane(p, width))
  }
  const w = f.width * pt,
    h = f.height * pt
  if (format === 'PDF') {
    const [{ jsPDF }, { svg2pdf }] = await Promise.all([import('jspdf'), import('svg2pdf.js')])
    const pdf = new jsPDF({
      orientation: w >= h ? 'landscape' : 'portrait',
      unit: 'pt',
      format: [w, h],
      compress: true,
      putOnlyUsedFonts: true,
    })
    pdf.addFileToVFS('plot.ttf', font)
    pdf.addFont('plot.ttf', 'PlotFont', 'normal')
    pdf.setFont('PlotFont', 'normal')
    pdf.setProperties({ title: f.selected.map((c) => chartInfo[c][0]).join(' · ') })
    await svg2pdf(copy, pdf, { width: w, height: h })
    return pdf.output('blob')
  }
  const style = document.createElementNS(svg.namespaceURI, 'style')
  style.textContent = `@font-face{font-family:PlotFont;src:url(data:font/ttf;base64,${font}) format("truetype")}`
  copy.prepend(style)
  copy.setAttribute('width', `${f.width}mm`)
  copy.setAttribute('height', `${f.height}mm`)
  const blob = new Blob([new XMLSerializer().serializeToString(copy)], { type: 'image/svg+xml' })
  if (format === 'SVG') return blob
  const canvas = document.createElement('canvas')
  canvas.width = Math.round((f.width * f.dpi) / 25.4)
  canvas.height = Math.round((f.height * f.dpi) / 25.4)
  if (canvas.width * canvas.height > 40_000_000) throw new Error('Reduce the figure size or PNG resolution.')
  const image = new Image(),
    url = URL.createObjectURL(blob)
  try {
    image.src = url
    await image.decode()
    canvas.getContext('2d')!.drawImage(image, 0, 0, canvas.width, canvas.height)
    const png = await new Promise<Blob>((ok, no) =>
      canvas.toBlob((b) => (b ? ok(b) : no(new Error('PNG rendering failed')))),
    )
    return pngDpi(new Uint8Array(await png.arrayBuffer()), f.dpi)
  } finally {
    URL.revokeObjectURL(url)
  }
}

// Canvas writes 96 dpi metadata, independent of the requested pixel count.
// Insert a physical-dimensions chunk immediately after IHDR and drop any old one.
function pngDpi(bytes: Uint8Array<ArrayBuffer>, dpi: number) {
  const data = new Uint8Array(21),
    view = new DataView(data.buffer)
  view.setUint32(0, 9)
  data.set([112, 72, 89, 115], 4)
  view.setUint32(8, Math.round(dpi / 0.0254))
  view.setUint32(12, Math.round(dpi / 0.0254))
  data[16] = 1
  let crc = -1
  for (const x of data.slice(4, 17)) {
    crc ^= x
    for (let i = 0; i < 8; i++) crc = (crc >>> 1) ^ (crc & 1 ? 0xedb88320 : 0)
  }
  view.setUint32(17, crc ^ -1)
  const parts: BlobPart[] = [bytes.slice(0, 33), data]
  const reader = new DataView(bytes.buffer)
  for (let i = 33; i < bytes.length;) {
    const end = i + reader.getUint32(i) + 12
    if (reader.getUint32(i + 4) !== 0x70485973) parts.push(bytes.slice(i, end))
    i = end
  }
  return new Blob(parts, { type: 'image/png' })
}
