// The six pipeline stages, in run order. A stage appears in the sidebar
// whether or not it has been built; `manifest.json`, written by each stage's
// export step, is what decides which are selectable. That way the viewer shows
// the shape of the whole pipeline from the start and fills in as work lands,
// rather than pretending stages do not exist until they do.
export const STAGES = [
  { slug: 'receptors',  order: 1, step: '01', title: 'Search regions', subtitle: 'Receptor preparation and the three search regions', chapter: '3.1' },
  { slug: 'library',    order: 2, step: '02', title: 'Drug library',   subtitle: 'ChEMBL approved drugs, standardised and built in 3D', chapter: '3.2' },
  { slug: 'validation', order: 3, step: '03', title: 'Validation',     subtitle: 'Redocking, cross-docking and enrichment', chapter: '3.4' },
  { slug: 'screening',  order: 4, step: '04', title: 'Screening',      subtitle: 'Docked, filtered and ranked compounds', chapter: '3.3-3.6' },
  { slug: 'safety',     order: 5, step: '05', title: 'Safety',         subtitle: 'Paediatric regulatory and exposure evidence', chapter: '3.8' },
  { slug: 'report',     order: 6, step: '06', title: 'Report',         subtitle: 'The three axes, reported separately', chapter: '3.7, 3.9' },
]
