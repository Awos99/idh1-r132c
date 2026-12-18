import { STAGES } from './stages.js'

export function nodes(f) {
  const fmt = n => n.toLocaleString('en-GB')
  const r = f.regions
  const l = f.library
  const m = f.md.counts
  const outputs = {
    receptors: `${r.entries} dimers · ${r.built} boxes · pH ${f.protonation.ph}`,
    library: `${fmt(l.substances)} parents · ${fmt(l.with3d)} 3D forms`,
    regions: r.list.join(' · '),
    validation: `${f.redock.copiesOk}/${f.redock.copies} poses recovered · ${f.consensus.ef_1pct}× EF1% against matched drugs`,
    screening: `${fmt(f.screen.substances)} docked · ${f.screen.shortlist} shortlisted`,
    safety: `${f.safety.withAgeUnder12} with FDA use below age ${f.safety.gateAge} · ${f.report.chronicPlausible} in Tier 1`,
    md: `${m.stable}/${m.total} stable poses over the assessment window`,
    report: `Track A · ${f.trackA.length} paediatric hypotheses     /     Track B · ${f.trackB.length} blind oral hypotheses`,
  }
  return STAGES.slice(1).map(s => ({
    ...s, id: s.slug, lines: [s.subtitle], out: outputs[s.slug],
    col: s.order <= 2 ? s.order - 1 : 'span',
    kind: s.slug === 'report' ? 'answer' : undefined,
  }))
}

export const EDGES = [
  ['receptors', 'regions'], ['library', 'regions'], ['regions', 'validation'],
  ['validation', 'screening'], ['screening', 'safety'], ['safety', 'md'], ['md', 'report'],
]
