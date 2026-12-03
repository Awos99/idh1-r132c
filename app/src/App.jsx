import { useEffect, useRef, useState } from 'react'
import { STAGES } from './stages.js'
import LibraryStage from './stages/LibraryStage.jsx'
import ValidationStage from './stages/ValidationStage.jsx'
import ReceptorsStage from './stages/ReceptorsStage.jsx'
import RegionsStage from './stages/RegionsStage.jsx'
import ScreeningStage from './stages/ScreeningStage.jsx'
import SafetyStage from './stages/SafetyStage.jsx'
import MdStage from './stages/MdStage.jsx'
import ReportStage from './stages/ReportStage.jsx'
import Overview from './stages/Overview.jsx'
import StepProcessDiagram from './components/StepProcessDiagram.jsx'

// One section component per stage. A stage with no entry here is listed in the
// sidebar but not selectable, which is the honest rendering of "not built yet".
const SECTIONS = {
  receptors: ReceptorsStage,
  library: LibraryStage,
  regions: RegionsStage,
  validation: ValidationStage,
  screening: ScreeningStage,
  safety: SafetyStage,
  md: MdStage,
  report: ReportStage,
}

// Which exported dataset each stage needs before it can be opened. Most
// stages are named after their own data; `regions` reads what the validation
// export writes, and `md` reads the screening/MD exports.
const NEEDS = { regions: 'validation', md: 'screening' }

export default function App() {
  const [ready, setReady] = useState(null)
  // Every figure the prose asserts, computed by
  // pipeline/03_validation/10_facts.py. Nothing in the interface may state a
  // measured number that is not read from here.
  const [facts, setFacts] = useState({})
  const [active, setActive] = useState('overview')
  const [theme, setTheme] = useState(() =>
    window.matchMedia?.('(prefers-color-scheme: dark)').matches ? 'dark' : 'light'
  )
  const mainRef = useRef(null)

  useEffect(() => {
    document.documentElement.setAttribute('data-theme', theme)
  }, [theme])

  useEffect(() => {
    mainRef.current?.scrollTo({ top: 0, behavior: 'instant' })
  }, [active])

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
        <div style={{ marginTop: 24, paddingTop: 14, borderTop: '1px solid rgba(255,255,255,0.1)' }}>
          <button
            className="nav-item"
            onClick={() => setTheme((t) => (t === 'dark' ? 'light' : 'dark'))}
            style={{ fontSize: 12, color: '#94a3b8' }}
          >
            <span className="step">{theme === 'dark' ? '☀' : '☾'}</span>
            {theme === 'dark' ? 'Switch to light mode' : 'Switch to dark mode'}
          </button>
        </div>
      </aside>

      <main className="main" ref={mainRef}>
        {ready === null ? (
          <p className="muted">Loading…</p>
        ) : active === 'overview' ? (
          <Overview onOpen={setActive} ready={mapReady} facts={facts} />
        ) : Section ? (
          <>
            <div style={{
              display: 'flex',
              alignItems: 'center',
              justifyContent: 'space-between',
              flexWrap: 'wrap',
              gap: 8,
              marginBottom: 14,
              paddingBottom: 10,
              borderBottom: '1px solid var(--rule)',
            }}>
              <button className="backlink" style={{ margin: 0 }} onClick={() => setActive('overview')}>
                ← Overview map
              </button>
              <div style={{ display: 'flex', gap: 4, flexWrap: 'wrap', alignItems: 'center' }}>
                {STAGES.filter((s) => s.step).map((s) => {
                  const isCurr = s.slug === active
                  const ok = available(s.slug)
                  return (
                    <button
                      key={s.slug}
                      disabled={!ok}
                      onClick={() => setActive(s.slug)}
                      title={`${s.step} · ${s.title}`}
                      style={{
                        border: '1px solid ' + (isCurr ? 'var(--accent)' : 'var(--rule)'),
                        background: isCurr ? 'var(--accent-soft)' : 'transparent',
                        color: isCurr ? 'var(--accent)' : 'var(--ink-soft)',
                        fontWeight: isCurr ? 600 : 400,
                        fontSize: 11,
                        padding: '3px 8px',
                        borderRadius: 999,
                        cursor: ok ? 'pointer' : 'default',
                        opacity: ok ? 1 : 0.45,
                      }}
                    >
                      {s.step} {s.title}
                    </button>
                  )
                })}
              </div>
            </div>
            <StepProcessDiagram slug={active} stepNumber={stage?.step} />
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
