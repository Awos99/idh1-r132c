import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'

/**
 * A 3D view of one or more structures from the SDF the pipeline wrote.
 *
 * `models` is a list of { sdf, color, label }. Passing more than one overlays
 * them, which is how the crystal pose and our generated conformer are
 * compared. A single model is coloured by element; overlaid models are each
 * given one colour, because element colouring makes two structures
 * indistinguishable from each other.
 *
 * The structures shown are what the pipeline exported, never re-derived in the
 * browser: the point is to see what will be docked.
 */
function hashSdf(s) {
  let h = 2166136261
  for (let i = 0; i < s.length; i++) {
    h ^= s.charCodeAt(i)
    h = Math.imul(h, 16777619)
  }
  return (h >>> 0).toString(36)
}

export default function MoleculeViewer({ models = [], label, height = 380 }) {
  const host = useRef(null)
  const viewer = useRef(null)
  const [error, setError] = useState(null)

  const present = models.filter((m) => m && m.sdf)
  const key = present.map((m) => `${m.color}:${hashSdf(m.sdf || '')}`).join('|')

  useEffect(() => {
    return () => {
      if (viewer.current) {
        try { viewer.current.clear() } catch {}
        viewer.current = null
      }
      const canvas = host.current?.querySelector('canvas')
      if (canvas) {
        const gl = canvas.getContext('webgl2') || canvas.getContext('webgl')
        gl?.getExtension('WEBGL_lose_context')?.loseContext()
        canvas.remove()
      }
    }
  }, [])

  useEffect(() => {
    if (!host.current) return
    if (!viewer.current) {
      viewer.current = $3Dmol.createViewer(host.current, {
        backgroundColor: 'white',
        antialias: true,
      })
    }
    const v = viewer.current
    v.clear()
    setError(null)

    if (present.length === 0) {
      v.render()
      return
    }

    try {
      present.forEach((m, i) => {
        v.addModel(m.sdf, 'sdf')
        const style =
          present.length === 1
            ? { stick: { radius: 0.13, colorscheme: 'Jmol' } }
            : { stick: { radius: 0.13, color: m.color } }
        v.setStyle({ model: i }, style)
      })
      v.zoomTo()
      v.render()
    } catch (e) {
      setError(String(e))
    }
  }, [key])

  // 3Dmol sizes against its container, so it has to be told when that changes.
  useEffect(() => {
    if (!host.current) return
    const ro = new ResizeObserver(() => {
      if (viewer.current) {
        viewer.current.resize()
        viewer.current.render()
      }
    })
    ro.observe(host.current)
    return () => ro.disconnect()
  }, [])

  return (
    <div>
      <div className="viewer" style={{ height }}>
        <div ref={host} style={{ position: 'absolute', inset: 0 }} />
        {present.length === 0 && !error && (
          <div className="viewer-empty">
            {label || 'Select a compound to see its prepared 3D structure'}
          </div>
        )}
        {error && <div className="viewer-empty">Could not render: {error}</div>}
      </div>
      {present.length > 1 && (
        <div className="legend">
          {present.map((m) => (
            <span key={m.label}>
              <i style={{ background: m.color }} />
              {m.label}
            </span>
          ))}
        </div>
      )}
    </div>
  )
}
