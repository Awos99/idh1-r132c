import { useEffect, useState } from 'react'
import { STAGES } from './stages.js'
import LibraryStage from './stages/LibraryStage.jsx'
import ValidationStage from './stages/ValidationStage.jsx'
import ReceptorsStage from './stages/ReceptorsStage.jsx'
import RegionsStage from './stages/RegionsStage.jsx'
import ScreeningStage from './stages/ScreeningStage.jsx'
import SafetyStage from './stages/SafetyStage.jsx'
import Overview from './stages/Overview.jsx'

// One section component per stage. A stage with no entry here is listed in the
// sidebar but not selectable, which is the honest rendering of "not built yet".
const SECTIONS = {
  receptors: ReceptorsStage,
  library: LibraryStage,
  regions: RegionsStage,
  validation: ValidationStage,
  screening: ScreeningStage,
  safety: SafetyStage,
}

// Which exported dataset each stage needs before it can be opened. Most
// stages are named after their own data; `regions` reads what the validation
// export writes, because the evidence for choosing a region is produced by
// docking into the candidates.
const NEEDS = { regions: 'validation' }

export default function App() {
  const [ready, setReady] = useState(null)
  // Every figure the prose asserts, computed by
  // pipeline/03_validation/10_facts.py. Nothing in the interface may state a
  // measured number that is not read from here.
  const [facts, setFacts] = useState({})
  const [active, setActive] = useState('overview')

  useEffect(() => {
    fetch('/data/manifest.json')
      .then((r) => (r.ok ? r.json() : { stages: [] }))
      .then((m) => setReady(new Set((m.stages || []).filter((s) => s.ready).map((s) => s.slug))))
      .catch(() => setReady(new Set()))
    fetch('/data/facts.json')
      .then((r) => (r.ok ? r.json() : {}))
      .then(setFacts)
      .catch(() => setFacts({}))
  }, [])

  const has = (slug) => ready?.has(NEEDS[slug] || slug)
  const available = (slug) =>
    slug === 'overview' ? true : has(slug) && SECTIONS[slug]
  const Section = available(active) ? SECTIONS[active] : null
  const stage = STAGES.find((s) => s.slug === active)

  // The map's own readiness set, in the slugs the map names.
  const mapReady = new Set(
    STAGES.filter((s) => s.slug !== 'overview' && available(s.slug))
      .map((s) => s.slug))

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
            <span className="step">{s.step || '—'}</span>
            {s.title}
          </button>
        ))}
      </aside>

      <main className="main">
        {ready === null ? (
          <p className="muted">Loading…</p>
        ) : active === 'overview' ? (
          <Overview onOpen={setActive} ready={mapReady} facts={facts} />
        ) : Section ? (
          <>
            <button className="backlink" onClick={() => setActive('overview')}>
              ← How it was built
            </button>
            <Section stage={stage} onOpen={setActive}
              ready={mapReady} facts={facts} />
          </>
        ) : (
          <>
            <button className="backlink" onClick={() => setActive('overview')}>
              ← How it was built
            </button>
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
