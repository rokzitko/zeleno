import { readFileSync } from 'node:fs'
import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

export default defineConfig({
  base: './',
  build: {
    license: { fileName: 'third-party-licenses.md' },
    // Keep the generated tables cacheable across UI changes.
    rolldownOptions: {
      output: { codeSplitting: { groups: [{ name: 'spectra', test: /\/src\/presets\.json$/ }] } },
    },
  },
  plugins: [
    react(),
    {
      name: 'zeleno-licenses',
      apply: 'build',
      generateBundle() {
        for (const [fileName, source] of Object.entries({
          'LICENSE.txt': '../LICENSE',
          'manrope-LICENSE.txt': 'node_modules/@fontsource-variable/manrope/LICENSE',
          'ibm-plex-mono-LICENSE.txt': 'node_modules/@fontsource/ibm-plex-mono/LICENSE',
        })) {
          this.emitFile({ type: 'asset', fileName, source: readFileSync(source, 'utf8') })
        }
      },
    },
  ],
  optimizeDeps: { include: ['jspdf', 'svg2pdf.js'] },
  worker: { format: 'es' },
})
