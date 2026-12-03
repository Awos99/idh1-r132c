// The 8 stages, in exact chronological and logical order:
//   05 Docking screen (2,066 -> 100)
//   06 Child safety   (profiles all 100 -> finds 4 chronic-daily <12 y)
//   07 AI & 25 ns MD  (tests locked 22-drug cohort from Steps 05 + 06 -> 15 stable)
//   08 Final candidates (combines all axes without distorting any rank)
export const STAGES = [
  { slug: 'overview',   order: 0, step: '',   title: 'Start here',       subtitle: 'Plain-English guide to the 8 steps', chapter: '3' },
  { slug: 'receptors',  order: 1, step: '01', title: 'The protein',      subtitle: 'Mutant IDH1 structures and candidate pockets', chapter: '3.1' },
  { slug: 'library',    order: 2, step: '02', title: 'The drug library', subtitle: 'Approved medicines prepared in 3D', chapter: '3.2' },
  { slug: 'regions',    order: 3, step: '03', title: 'Where to search',  subtitle: 'Proving 3 pocket regions are enough', chapter: '3.3' },
  { slug: 'validation', order: 4, step: '04', title: 'Accuracy check',   subtitle: 'Redocking, 50-active R132C benchmark & 3-seed check', chapter: '3.4' },
  { slug: 'screening',  order: 5, step: '05', title: 'Docking screen',   subtitle: '2,066 drugs narrowed to the 100-drug shortlist', chapter: '3.5' },
  { slug: 'safety',     order: 6, step: '06', title: 'Child safety',     subtitle: 'All 100 shortlisted drugs checked on FDA, EMA & trials', chapter: '3.8' },
  { slug: 'md',         order: 7, step: '07', title: 'AI & 25 ns MD',    subtitle: 'Deep physics in water (22 drugs) & steered Boltz-2', chapter: '3.7' },
  { slug: 'report',     order: 8, step: '08', title: 'Final candidates', subtitle: 'Binding, 25 ns MD, cartilage & child safety side by side', chapter: '3.9' },
]
