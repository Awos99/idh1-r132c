// The eight steps follow the research workflow. Measurements come from the stage exports.
export const STAGES = [
  ['overview', 'Overview', 'Study design and results'],
  ['receptors', 'The protein', 'Mutant IDH1 structures and candidate regions'],
  ['library', 'The drug library', 'Approved medicines and their 3D forms'],
  ['regions', 'Where to search', 'Symmetry, merged boxes and steric fit'],
  ['validation', 'Accuracy check', 'Enrichment, repeatability and pose recovery'],
  ['screening', 'Docking screen', 'Consensus ranking, pose checks and closed wild-type IDH1'],
  ['safety', 'Paediatric evidence', 'FDA labels, EMA records and clinical trials'],
  ['md', 'Boltz-2 and MD', 'Steered co-folding and explicit-solvent molecular dynamics'],
  ['report', 'Final candidates', 'Binding, tissue properties and paediatric evidence'],
].map(([slug, title, subtitle], order) => ({
  slug, title, subtitle, order, step: order ? String(order).padStart(2, '0') : '',
}))
