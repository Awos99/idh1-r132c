import { STAGES } from './stages.js'

export function nodes(f, guides) {
  const fmt = n => n.toLocaleString('en-GB')
  const r = f.regions
  const l = f.library
  const m = f.md.counts
  const outputs = {
    receptors: `${r.entries} protein structures · ${r.built} possible search areas`,
    library: `${fmt(l.substances)} distinct drugs · ${fmt(l.with3d)} 3D forms`,
    regions: `${r.screened} focused regions selected`,
    validation: `${f.redock.copiesOk} of ${f.redock.copies} known positions recovered`,
    screening: `${fmt(f.screen.substances)} drugs tested · ${f.screen.shortlist} shortlisted`,
    safety: `${f.safety.withAgeUnder12} with labelled use below age ${f.safety.gateAge}`,
    md: `${m.stable} of ${m.total} positions stayed stable in simulation`,
    report: `${f.trackA.length} candidates from the paediatric review · ${f.trackB.length} from the independent search`,
  }
  return STAGES.slice(1).map(s => ({
    ...s, id: s.slug, lines: [guides[s.slug].question], out: outputs[s.slug],
    col: s.order <= 2 ? s.order - 1 : 'span',
    kind: s.slug === 'report' ? 'answer' : undefined,
  }))
}

export const EDGES = [
  ['receptors', 'regions'], ['library', 'regions'], ['regions', 'validation'],
  ['validation', 'screening'], ['screening', 'safety'], ['safety', 'md'], ['md', 'report'],
]
