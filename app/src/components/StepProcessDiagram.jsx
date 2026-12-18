import { STAGES } from '../stages.js'

const sources = {
  receptors: ['receptors/receptors'],
  library: ['library/crystal_check/crystal_check', 'library/summary', 'library/index'],
  regions: ['validation/regions'],
  validation: ['validation/validation', 'validation/phase1', 'validation/scoring'],
  screening: ['screen/ranking', 'screen/shortlist', 'screen/sites', 'screen/phase1', 'screen/size_bias', 'screen/protonation'],
  safety: ['report/report', 'safety/axis', 'safety/ladder', 'safety/studies', 'safety/phase1'],
  md: ['screen/phase2_md', 'screen/phase2_boltz'],
  report: ['report/candidate_context', 'report/report', 'report/limitations', 'screen/phase2_md'],
}
export default function StepProcessDiagram({ stage, onOpen }) {
  const previous = STAGES[stage.order - 1]
  return (
    <nav className="stage-nav" aria-label="Stage navigation">
      <button className="backlink" onClick={() => onOpen(previous.slug)}>← {previous.title}</button>
      <span>Step {stage.order} of {STAGES.length - 1} · {stage.title}</span>
      <details className="sources">
        <summary>Data sources</summary>
        {['facts', ...sources[stage.slug]].map(file => <a key={file} href={`./data/${file}.json`} download>
          {file}.json
        </a>)}
      </details>
    </nav>
  )
}
