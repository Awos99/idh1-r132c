// The stages, in the order the ARGUMENT runs. `flow.js` draws the same order
// as a graph; this list is the sidebar's version of it.
//
// A stage appears whether or not it has been built; `manifest.json`, written
// by each stage's export step, decides which are selectable, so the viewer
// shows the shape of the whole study from the start and fills in as work
// lands rather than pretending stages do not exist until they do.
//
// `regions` is its own stage rather than a tab inside validation. Choosing
// the search regions is an experiment with its own inputs, its own
// pre-registered thresholds and its own conclusion; filing it under
// "validation" made the study's central reduction, twelve regions to three,
// look like a footnote to the redocking.
export const STAGES = [
  { slug: 'overview',   order: 0, step: '',   title: 'How it was built', subtitle: 'The whole study as one map', chapter: '3' },
  { slug: 'receptors',  order: 1, step: '01', title: 'The protein',      subtitle: 'Receptor preparation and the twelve candidate regions', chapter: '3.1' },
  { slug: 'library',    order: 2, step: '02', title: 'The drug library', subtitle: 'ChEMBL approved drugs, standardised and built in 3D', chapter: '3.2' },
  { slug: 'regions',    order: 3, step: '03', title: 'Which regions',    subtitle: 'Choosing where to search, and proving it is enough', chapter: '3.3' },
  { slug: 'validation', order: 4, step: '04', title: 'Does it work',     subtitle: 'Redocking the deposited ligands', chapter: '3.4' },
  { slug: 'screening',  order: 5, step: '05', title: 'Screening',        subtitle: 'Docked, filtered and ranked compounds', chapter: '3.5' },
  { slug: 'safety',     order: 6, step: '06', title: 'Safety',           subtitle: 'Paediatric regulatory and exposure evidence', chapter: '3.8' },
  { slug: 'report',     order: 7, step: '07', title: 'Report',           subtitle: 'The three axes, reported separately', chapter: '3.9' },
]
