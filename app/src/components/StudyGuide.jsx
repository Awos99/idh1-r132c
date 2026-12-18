import { STAGES } from '../stages.js'
import { count } from '../guide.js'
import ProteinTrace from './ProteinTrace.jsx'

function Comparison({ guide }) {
  if (!guide.chart) return <ProteinTrace />
  const [title, rows] = guide.chart
  const scale = Math.max(...rows.map(([,n]) => n), 1)
  return <figure className="comparison">
    <figcaption>{title}</figcaption>
    {rows.map(([label, n]) => <div className="measure" key={label}>
      <span>{label}</span><b>{count(n)}</b>
      <div aria-hidden="true"><i style={{width: `${n/scale*100}%`}}/></div>
    </div>)}
    <p>{guide.note}</p>
  </figure>
}

export function StudyGuide({ guide, stage, ready, facts }) {
  const next = STAGES[stage.order + 1]
  return <article className="guide">
    <h1>{guide.question}</h1>
    <p className="purpose">{guide.why}</p>
    <div className="guide-body">
      <ol className="parts">
        {guide.parts.map((part, i) => <li key={part.id}>
          <a href={`#${stage.slug}/${part.id}`}>
            <span className="part-no">{stage.order}.{i+1}</span>
            <div>
              <h2>{part.title}</h2>
              <p>{part.explanation}</p>
              <span className="inspect">See the evidence <span aria-hidden="true">›</span></span>
            </div>
          </a>
        </li>)}
      </ol>
      <aside className="illustration"><Comparison guide={guide} /></aside>
    </div>
    {stage.slug === 'report' && <PaediatricContext facts={facts} />}
    <section className="takeaway">
      <h2>What we learnt</h2>
      <p>{guide.result}</p>
      {next && ready.has(next.slug) && <a className="continue" href={`#${next.slug}`}>Next · {next.title} →</a>}
      {!next && <a className="continue" href="#report/summary">Compare the candidates →</a>}
    </section>
  </article>
}

export function Evidence({ guide, stage, part, ready, children }) {
  const index = guide.parts.indexOf(part)
  const next = guide.parts[index+1]
  const following = STAGES[stage.order + 1]
  return <>
    <nav className="part-nav" aria-label="Substeps">
      <a href={`#${stage.slug}`}>← Step guide</a>
      {guide.parts.map((p,i) => <a key={p.id} href={`#${stage.slug}/${p.id}`}
        aria-current={p === part ? 'page' : undefined}>{stage.order}.{i+1} {p.label}</a>)}
    </nav>
    <div className="evidence-intro">
      <h1>{part.title}</h1>
      <p>{part.explanation}</p>
      <p className="reading"><strong>How to read this</strong> {part.reading}</p>
    </div>
    {children}
    <nav className="part-footer" aria-label="Continue reading">
      <a href={`#${stage.slug}`}>← Back to the step guide</a>
      {next && <a href={`#${stage.slug}/${next.id}`}>{stage.order}.{index+2} {next.title} →</a>}
      {!next && following && ready.has(following.slug) &&
        <a href={`#${following.slug}`}>Next · {following.title} →</a>}
      {!next && !following && <a href="#overview">Return to the study overview →</a>}
    </nav>
  </>
}

function PaediatricContext({ facts }) {
  // Use the reviewed age and duration from the shortlist, alongside the
  // limitations of the stable candidates. Avoid implying long-term child use.
  const leads = facts.trackA.map(c => facts.reportData.sub12.find(d => d.id === c.parent_chembl_id))
  return <section className="child-context">
    <h2>What does the evidence in children actually cover?</h2>
    {leads.map(d => <div key={d.id}>
      <h3>{d.name[0] + d.name.slice(1).toLowerCase()} · from age {d.minAge}</h3>
      <p>{facts.candidateContext[d.id].childUse}</p>
      <p>{facts.candidateContext[d.id].caution}</p>
    </div>)}
    <a href="#report/ages">Read the age and duration review →</a>
  </section>
}
