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

export const NODES = [
  {
    id: 'protein', slug: 'receptors', step: '1', col: 0,
    title: 'The protein',
    lines: ['3 crystal structures, one R132C and two R132H',
            'waters discarded, cofactor kept, protonated at pH 7.1'],
    out: '3 prepared receptors · 12 candidate regions',
  },
  {
    id: 'library', slug: 'library', step: '2', col: 1,
    title: 'The drug library',
    lines: ['ChEMBL, approved somewhere in the world',
            'salts stripped, pH 7.1, 3D conformers built'],
    out: '5,381 dockable records · 2,114 substances',
  },
  {
    id: 'selection', slug: 'regions', step: '3', col: 'span', kind: 'group',
    title: 'Which regions do we actually need?',
    lines: ['a · are the two copies of the pocket the same?  Cα geometry',
            'b · the same question asked by docking, not geometry',
            'c · can one region covering the cleft replace them?',
            '      20 library compounds, threshold fixed beforehand'],
    out: null,
  },
  {
    id: 'answer', col: 'span', kind: 'answer',
    title: 'Three search regions',
    lines: ['6IO0 A (R132C) · 6U4J A (R132H) · 8T7O X (R132H)',
            'one sub-pocket per structure, down from twelve'],
  },
  {
    id: 'validation', slug: 'validation', step: '4', col: 'span', kind: 'group',
    title: 'Does the method work?',
    lines: ['redock the three known drugs into those regions',
            'settings compared · pose plausibility · cost measured'],
    out: '4 of 5 copies · 2 of 3 molecules · limits recorded',
  },
  {
    id: 'screen', step: '5', col: 'span', kind: 'todo',
    title: 'Screen the library',
    lines: ['16,143 site-region runs at exhaustiveness 8, about 133 GPU-hours'],
  },
  {
    id: 'rank', step: '6', col: 0, kind: 'todo',
    title: 'Rank',
    lines: ['pose rule, then score'],
  },
  {
    id: 'safety', step: '7', col: 1, kind: 'todo',
    title: 'Paediatric safety',
    lines: ['regulatory and exposure evidence'],
  },
  {
    id: 'report', step: '8', col: 'span', kind: 'todo',
    title: 'A hypothesis set',
    lines: ['the three axes reported separately, never as a treatment'],
  },
]

export const EDGES = [
  ['protein', 'selection'],
  ['library', 'selection'],
  ['selection', 'answer'],
  ['answer', 'validation'],
  ['validation', 'screen'],
  ['screen', 'rank'],
  ['screen', 'safety'],
  ['rank', 'report'],
  ['safety', 'report'],
]
