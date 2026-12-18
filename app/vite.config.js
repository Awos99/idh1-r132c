import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// Restore the gh-pages snapshot or run the stage exporters to populate public/data/.
export default defineConfig({
  // Hash navigation keeps assets relative to the project directory on GitHub Pages.
  base: './',
  plugins: [react()],
  server: { port: 5173, open: false },
})
