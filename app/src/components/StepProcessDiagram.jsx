import { STAGES } from '../stages.js'
import { nodes } from '../flow.js'

const sources = {
  receptors: ['receptors/receptors'],
  library: ['library/summary', 'library/index'],
  regions: ['validation/regions', 'facts'],
  validation: ['validation/validation', 'validation/phase1', 'validation/scoring'],
  screening: ['screen/ranking', 'screen/shortlist', 'screen/sites', 'screen/phase1', 'screen/size_bias', 'screen/protonation'],
  safety: ['safety/axis', 'safety/ladder', 'safety/studies', 'safety/phase1'],
  md: ['screen/phase2_md', 'screen/phase2_boltz'],
  report: ['report/report', 'report/limitations', 'screen/phase2_md'],
}
export default function StepProcessDiagram({ stage, onOpen, facts }) {
  const next = STAGES[stage.order + 1]
  return (
    <nav className="stage-nav" aria-label="Stage navigation">
      <button className="backlink" onClick={() => onOpen('overview')}>← Overview</button>
      <span>Step {stage.step} of {STAGES.length - 1}</span>
      {next && <button className="backlink" onClick={() => onOpen(next.slug)}>{next.title} →</button>}
      <details className="sources">
        <summary>Data sources</summary>
        {sources[stage.slug].map(file => <a key={file} href={`./data/${file}.json`} download>
          {file}.json
        </a>)}
      </details>
      <div>{nodes(facts).find(n => n.slug === stage.slug).out}</div>
    </nav>
  )
}
