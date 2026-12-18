import { defineConfig } from '@playwright/test'
export default defineConfig({
  testDir: 'tests',
  testMatch: '**/*.spec.ts',
  use: { baseURL: 'http://127.0.0.1:4217/nano/', viewport: { width: 1360, height: 890 } },
  webServer: {
    command: 'npm run preview -- --base /nano/ --port 4217 --strictPort',
    url: 'http://127.0.0.1:4217/nano/',
  },
})
