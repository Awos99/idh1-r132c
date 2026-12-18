// The eight steps follow the research workflow. Measurements come from the stage exports.
export const STAGES = [
  ['overview', 'Overview', 'Study design and results'],
  ['receptors', 'The protein', 'Mutant IDH1 structures and candidate regions'],
  ['library', 'The drug library', 'Approved medicines and their 3D forms'],
  ['regions', 'Where to search', 'Symmetry, merged boxes and steric fit'],
  ['validation', 'Accuracy check', 'Enrichment, repeatability and pose recovery'],
  ['screening', 'Screening the drugs', 'Consensus ranking, pose checks and closed wild-type IDH1'],
  ['safety', 'Safety in children', 'FDA labels, EMA records and clinical trials'],
  ['md', 'Simulating movement', 'Steered co-folding and explicit-solvent molecular dynamics'],
  ['report', 'Research candidates', 'Binding, tissue properties and paediatric evidence'],
].map(([slug, title, subtitle], order) => ({
  slug, title, subtitle, order, step: order ? String(order).padStart(2, '0') : '',
}))
