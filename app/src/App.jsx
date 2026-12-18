import { useEffect, useLayoutEffect, useRef, useState } from 'react'
import { StudyGuide, Evidence } from './components/StudyGuide.jsx'
import { studyGuide } from './guide.js'
import { loadStudy } from './study.js'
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
  const [facts, setFacts] = useState(null)
  const [error, setError] = useState(null)
  const fromHash = () => location.hash.slice(1)
  const [route, select] = useState(fromHash)
  const [slug, detail] = route.split('/')
  const stage = STAGES.find(s => s.slug === slug) || STAGES[0]
  const active = stage.slug
  const setActive = slug => { location.hash = slug }
  useEffect(() => {
    const sync = () => select(fromHash())
    window.addEventListener('hashchange', sync)
    return () => window.removeEventListener('hashchange', sync)
  }, [])
  const [theme, setTheme] = useState(() =>
    window.matchMedia?.('(prefers-color-scheme: dark)').matches ? 'dark' : 'light'
  )
  const mainRef = useRef(null)

  useEffect(() => {
    document.documentElement.setAttribute('data-theme', theme)
  }, [theme])

  useLayoutEffect(() => {
    mainRef.current?.focus({ preventScroll: true })
    mainRef.current?.scrollTo({ top: 0, behavior: 'instant' })
  }, [route, facts])

  useEffect(() => {
    loadStudy().then(setFacts).catch(e => setError(e.message))
  }, [])

  if (error) return <main className="main" role="alert"><h1>Study data unavailable</h1>
    <p>{error}</p><button className="tab" onClick={() => location.reload()}>Retry</button></main>
  if (!facts) return <main className="main" role="status">Loading study exports…</main>
  const ready = new Set(facts.manifest.stages.filter(s => s.ready).map(s => s.slug))
  const has = (slug) => ready?.has(NEEDS[slug] || slug)
  const available = (slug) =>
    slug === 'overview' ? true : has(slug) && SECTIONS[slug]
  const Section = available(active) ? SECTIONS[active] : null
  const guides = studyGuide(facts)
  const guide = guides[active]
  const part = guide?.parts.find(p => p.id === detail)

  // The map's own readiness set, in the slugs the map names.
  const mapReady = new Set(
    STAGES.filter((s) => s.slug !== 'overview' && available(s.slug))
      .map((s) => s.slug))

  return (
    <div className="shell">
      <aside className="sidebar">
        <div className="brand">IDH1 R132C</div>
        <div className="brand-sub">Drug screening for childhood Ollier disease</div>
        <p className="nav-label">Study steps</p>
        {STAGES.map((s) => (
          <button
            key={s.slug}
            className={`nav-item ${s.slug === active ? 'active' : ''}`}
            disabled={!available(s.slug)}
            onClick={() => setActive(s.slug)}
            aria-current={s.slug === active ? "page" : undefined}
            title={available(s.slug) ? s.subtitle : 'Not built yet'}
          >
            <span className="step">{s.step || '·'}</span>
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

      <div className="mobile-nav">
        <select aria-label="Study step" value={active} onChange={e => setActive(e.target.value)}>
          {STAGES.map(s => <option key={s.slug} value={s.slug} disabled={!available(s.slug)}>{s.step} {s.title}</option>)}
        </select>
        <button className="tab" onClick={() => setTheme(theme === 'dark' ? 'light' : 'dark')}>
          {theme === 'dark' ? 'Light' : 'Dark'}
        </button>
      </div>
      <main className="main" ref={mainRef} tabIndex={-1}>
        {active === 'overview' ? (
          <Overview onOpen={setActive} ready={mapReady} facts={facts} guides={guides} />
        ) : Section ? (
          <>
            <StepProcessDiagram key={route} stage={stage} onOpen={setActive} />
            {part ? (
              <Evidence guide={guide} stage={stage} part={part} ready={mapReady}>
                <Section onOpen={setActive} part={part.id} facts={facts} />
              </Evidence>
            ) : <StudyGuide guide={guide} stage={stage} ready={mapReady} facts={facts} />}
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
        <footer className="study-footer">
          <span>© 2026 Amos Wolf · Research findings only</span>
          <a href="./LICENSE.txt">MIT software licence</a>
          <a href="./sources.html">Data sources and acknowledgements</a>
        </footer>
      </main>
    </div>
  )
}
