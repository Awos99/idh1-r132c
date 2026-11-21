import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'

/**
 * A 3D view of one prepared ligand, from the SDF the pipeline wrote.
 *
 * The structure shown is the conformer that stage 02 actually exported, not a
 * fresh embedding generated in the browser: the point of the viewer is to see
 * what will be docked, so re-deriving geometry here would show something else.
 */
export default function MoleculeViewer({ sdf, label }) {
  const host = useRef(null)
  const viewer = useRef(null)
  const [error, setError] = useState(null)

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

    if (!sdf) {
      v.render()
      return
    }

    try {
      v.addModel(sdf, 'sdf')
      // Element colouring on sticks: small enough molecules that sticks read
      // better than cartoon or spheres, and heteroatoms stay identifiable.
      v.setStyle({}, { stick: { radius: 0.13, colorscheme: 'Jmol' } })
      v.addStyle({ elem: 'H' }, { stick: { radius: 0.07, colorscheme: 'Jmol' } })
      v.zoomTo()
      v.render()
    } catch (e) {
      setError(String(e))
    }
  }, [sdf])

  // 3Dmol sizes against the container, so it has to be told when that changes.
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
    <div className="viewer">
      <div ref={host} style={{ position: 'absolute', inset: 0 }} />
      {!sdf && !error && (
        <div className="viewer-empty">
          {label || 'Select a compound to see its prepared 3D structure'}
        </div>
      )}
      {error && <div className="viewer-empty">Could not render: {error}</div>}
    </div>
  )
}
