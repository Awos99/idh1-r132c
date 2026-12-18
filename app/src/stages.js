// The navigation order follows the thesis. Measurements come from the stage exports.
export const STAGES = [
  ['overview', 'Overview', 'Study design and results', '3–4'],
  ['receptors', 'The protein', 'Mutant IDH1 structures and candidate regions', '3.1'],
  ['library', 'The drug library', 'Approved medicines and their 3D forms', '3.2'],
  ['regions', 'Where to search', 'Symmetry, merged boxes and steric fit', '3.3'],
  ['validation', 'Accuracy check', 'Enrichment, repeatability and pose recovery', '3.4'],
  ['screening', 'Docking screen', 'Consensus ranking, pose checks and closed wild-type IDH1', '3.5'],
  ['safety', 'Paediatric evidence', 'FDA labels, EMA records and clinical trials', '3.7'],
  ['md', 'Boltz-2 and MD', 'Steered co-folding and explicit-solvent molecular dynamics', '3.8'],
  ['report', 'Final candidates', 'Binding, tissue properties and paediatric evidence', '3.6, 3.9'],
].map(([slug, title, subtitle, chapter], order) => ({
  slug, title, subtitle, chapter, order, step: order ? String(order).padStart(2, '0') : '',
}))
