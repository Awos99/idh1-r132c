/*
  The study as a graph, defined once.

  The sidebar lists stages in the order the PIPELINE FOLDERS run, which is how
  the code is arranged. This file states the order the ARGUMENT runs in, which
  is what a reader needs and is not the same thing. Both exist; only this one
  explains why anything was done.

  The dependency that matters, and that a folder listing cannot show: step 3
  consumes the drug library. Choosing the search regions is itself an
  experiment, and the experiment that rejected the merged region needed 20
  library compounds to run on. That is what makes "three regions" a measured
  result rather than an assumption, so the edge from the library to step 3 is
  load-bearing and must stay drawn.

  `slug` points at a stage in STAGES; a node with no slug is not built yet and
  renders greyed and unclickable.
*/

export function nodes(f = {}) {
  const n = (v, alt = '…') => v == null ? alt : v.toLocaleString()
  return [
  {
    id: 'protein', slug: 'receptors', step: '01', col: 0,
    title: 'The protein',
    lines: [`${n(f.regions?.entries)} crystal structures, one R132C and two R132H`,
            `waters discarded, cofactor kept, protonated at pH ${n(f.protonation?.ph)}`],
    out: `${n(f.regions?.entries)} prepared receptors · ${n(f.regions?.built)} candidate regions`,
  },
  {
    id: 'library', slug: 'library', step: '02', col: 1,
    title: 'The drug library',
    lines: ['ChEMBL, approved somewhere in the world',
            `salts stripped, pH ${n(f.protonation?.ph)}, 3D conformers built`],
    out: `${n(f.library?.with3d)} dockable records · ${n(f.library?.substances)} substances`,
  },
  {
    id: 'selection', slug: 'regions', step: '03', col: 'span', kind: 'group',
    title: 'Which regions do we actually need?',
    lines: ['a · are the two copies of the pocket the same?  Cα geometry',
            'b · the same question asked by docking, not geometry',
            'c · can one region covering the cleft replace them?',
            `      ${n(f.merged?.compounds)} library compounds, threshold fixed beforehand`],
    out: null,
  },
  {
    id: 'answer', col: 'span', kind: 'answer',
    title: `${n(f.regions?.screened)} search regions`.replace(/^3 /, 'Three '),
    lines: [(f.regions?.list || []).join(' · ') || '…',
            `one sub-pocket per structure, down from ${n(f.regions?.built)}`],
  },
  {
    id: 'validation', slug: 'validation', step: '04', col: 'span', kind: 'group',
    title: 'Does the method work?',
    lines: ['redock the three known drugs into those regions',
            'settings compared · pose plausibility · MM-GBSA check · cost measured'],
    out: `${n(f.redock?.copiesOk)} of ${n(f.redock?.copies)} copies · `
       + `${n(f.redock?.drugsOk)} of ${n(f.redock?.drugs)} molecules · limits recorded`,
  },
  {
    id: 'screen', slug: 'screening', step: '05a', col: 'span',
    title: 'Screen the library',
    lines: [
      f.cost?.measuredGpuHours != null
        ? `${n(f.cost?.runs)} site-region runs, ${Math.round(f.cost.measuredGpuHours).toLocaleString()} GPU-hours measured`
        : `${n(f.cost?.runs)} site-region runs, about ${n(f.cost?.gpuHours)} GPU-hours`,
      'nine poses kept per run, scored four ways',
    ],
    out: `${n(f.screen?.substances)} substances ranked`,
  },
  {
    id: 'rank', slug: 'screening', step: '05b', col: 'span',
    title: 'Rank, filter, and cross-check',
    lines: ['choose the score, measure its size bias and protonation sensitivity',
            'pose plausibility · stage 01 site rule · contact floor · Boltz-2 check'],
    out: `${n(f.screen?.shortlist)} compounds, ${n(f.screen?.flaggedInTop)} of them flagged`,
  },
  {
    id: 'safety', slug: 'safety', step: '06', col: 'span',
    title: 'Paediatric safety',
    lines: [`${n(f.safety?.labelStatements)} FDA label sections, ${n(f.safety?.paediatricStudies)} paediatric study records`,
            'two sources, crossed and never merged into a score'],
    out: `${n(f.safety?.withAgeUnder12)} establish use below age ${n(f.safety?.gateAge)}`,
  },
  {
    id: 'report', step: '07', col: 'span', kind: 'todo',
    title: 'A hypothesis set',
    lines: ['the binding and safety axes reported separately, never as a treatment'],
  },
  ]
}

export const EDGES = [
  ['protein', 'selection'],
  ['library', 'selection'],
  ['selection', 'answer'],
  ['answer', 'validation'],
  ['validation', 'screen'],
  ['screen', 'rank'],
  // Safety follows the RANKING, it does not run beside it. The assessment is
  // of the compounds the screen produced, so there is nothing for it to act
  // on until the list exists. An earlier version branched both out of the
  // screen and rejoined them at the report, which drew the two as
  // independent arms and misstated the study.
  ['rank', 'safety'],
  ['safety', 'report'],
]
