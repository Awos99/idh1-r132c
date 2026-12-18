import { copyFileSync } from 'node:fs'
import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// Serve the repository licence alongside the viewer in development and production.
copyFileSync(new URL('../LICENSE', import.meta.url), new URL('./public/LICENSE.txt', import.meta.url))

// Restore the gh-pages snapshot or run the stage exporters to populate public/data/.
export default defineConfig({
  // Hash navigation keeps assets relative to the project directory on GitHub Pages.
  base: './',
  plugins: [react()],
  server: { port: 5173, open: false },
})
