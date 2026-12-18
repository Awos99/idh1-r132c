// Use a single snapshot throughout navigation. Never substitute example results.
const files = {
  candidateContext: 'report/candidate_context', limitations: 'report/limitations', facts: 'facts', manifest: 'manifest', sites: 'screen/sites', plaus: 'screen/shortlist',
  screenAudit: 'screen/phase1', validationAudit: 'validation/phase1', safetyAudit: 'safety/phase1',
  md: 'screen/phase2_md', boltz: 'screen/phase2_boltz', reportData: 'report/report',
}

export async function loadStudy() {
  const entries = await Promise.all(Object.entries(files).map(async ([name, path]) => {
    const url = `./data/${path}.json`
    try {
      const response = await fetch(url)
      if (!response.ok) throw Error()
      return [name, await response.json()]
    } catch {
      throw Error(`Missing or unreadable export: ${url}`)
    }
  }))
  const { facts, ...study } = Object.fromEntries(entries)
  const { sites, plaus, md, reportData, validationAudit } = study
  if (sites.checked !== plaus.survivors || sites.rows.length !== reportData.compounds.length ||
      facts.screen.shortlist !== sites.rows.length || facts.screen.flaggedInTop !== sites.flaggedInTop ||
      !study.boltz.unsteered || !study.screenAudit.wtCounterdock.rows || !md.protocol.stability || !md.compounds.length) {
    throw Error('Inconsistent pipeline exports. Refresh the data before viewing results.')
  }
  const groups = {}
  for (const c of md.compounds) (groups[c.cohort] ??= []).push(c)
  const stable = group => groups[group].filter(c => c.stability_tier === 'stable')
  const trackA = stable('secondary_paediatric_sub12')
  const trackB = stable('primary_blind_go2')
  const consensus = validationAudit.enrichment.metrics.find(
    m => m.benchmark === 'vs_library_decoys' && m.score === 'consensus_cs_cv')
  return { ...facts, ...study, groups, trackA, trackB, consensus }
}
