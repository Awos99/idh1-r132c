import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// Data under public/data/ is written by the pipeline, not by hand, and is not
// tracked by git. Run the stage exporters to populate it.
export default defineConfig({
  plugins: [react()],
  server: { port: 5173, open: false },
})
