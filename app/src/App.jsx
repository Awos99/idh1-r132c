import { useEffect, useState } from 'react'
import { STAGES } from './stages.js'
import LibraryStage from './stages/LibraryStage.jsx'
import ValidationStage from './stages/ValidationStage.jsx'
import ReceptorsStage from './stages/ReceptorsStage.jsx'

// One section component per stage. A stage with no entry here is listed in the
// sidebar but not selectable, which is the honest rendering of "not built yet".
const SECTIONS = {
  receptors: ReceptorsStage,
  library: LibraryStage,
  validation: ValidationStage,
}

export default function App() {
  const [ready, setReady] = useState(null)
  const [active, setActive] = useState('receptors')

  useEffect(() => {
    fetch('/data/manifest.json')
      .then((r) => (r.ok ? r.json() : { stages: [] }))
      .then((m) => setReady(new Set((m.stages || []).filter((s) => s.ready).map((s) => s.slug))))
      .catch(() => setReady(new Set()))
  }, [])

  const available = (slug) => ready?.has(slug) && SECTIONS[slug]
  const Section = available(active) ? SECTIONS[active] : null
  const stage = STAGES.find((s) => s.slug === active)

  return (
    <div className="shell">
      <aside className="sidebar">
        <div className="brand">IDH1 R132C</div>
        <div className="brand-sub">in silico screening of approved drugs</div>
        <p className="nav-label">Pipeline</p>
        {STAGES.map((s) => (
          <button
            key={s.slug}
            className={`nav-item ${s.slug === active ? 'active' : ''}`}
            disabled={!available(s.slug)}
            onClick={() => setActive(s.slug)}
            title={available(s.slug) ? s.subtitle : 'Not built yet'}
          >
            <span className="step">{s.step}</span>
            {s.title}
          </button>
        ))}
      </aside>

      <main className="main">
        {ready === null ? (
          <p className="muted">Loading…</p>
        ) : Section ? (
          <Section stage={stage} />
        ) : (
          <>
            <h1>{stage.title}</h1>
            <p className="lede">{stage.subtitle}</p>
            <div className="card">
              <p className="muted" style={{ margin: 0 }}>
                This stage has not produced results yet. Run its export step and
                reload.
              </p>
            </div>
          </>
        )}
      </main>
    </div>
  )
}
