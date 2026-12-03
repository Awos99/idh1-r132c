/*
  The study as a clickable high-level flowchart, in exact chronological order:
    05 Docking screen (2,066 -> 100)
    06 Child safety   (all 100 -> 20 FDA <12 y, 4 chronic-daily no BBW)
    07 AI & 25 ns MD  (22-drug focus cohort from Steps 05 + 06 -> 15 stable)
    08 Final candidates (top blind oral + 2 paediatric <12 y MD-stable picks)
*/

export function nodes(f = {}) {
  const n = (v, alt = '…') => (v == null ? alt : v.toLocaleString())
  return [
    {
      id: 'protein', slug: 'receptors', step: '01', col: 0,
      title: 'The target protein',
      lines: [
        `${n(f.regions?.entries)} crystal structures of mutant IDH1 (1 R132C, 2 R132H)`,
        `cleaned and prepared at cellular pH ${n(f.protonation?.ph)}`,
      ],
      out: `${n(f.regions?.entries)} receptors · ${n(f.regions?.built)} candidate pockets`,
    },
    {
      id: 'library', slug: 'library', step: '02', col: 1,
      title: 'The drug library',
      lines: [
        'All approved medicines from ChEMBL',
        `standardised, protonated at pH ${n(f.protonation?.ph)}, built in 3D`,
      ],
      out: `${n(f.library?.substances)} approved drugs (${n(f.library?.with3d)} 3D forms)`,
    },
    {
      id: 'selection', slug: 'regions', step: '03', col: 'span', kind: 'group',
      title: 'Where on the protein should we search?',
      lines: [
        'Compared both dimer copies and tested a single merged box on 20 drugs',
        'Proved that searching 1 copy per structure is enough (no duplicate work)',
      ],
      out: null,
    },
    {
      id: 'answer', col: 'span', kind: 'answer',
      title: 'Three pocket regions selected',
      lines: [
        (f.regions?.list || []).join(' · ') || '6IO0 A · 6U4J A · 8T7O X',
        `narrowed from ${n(f.regions?.built)} candidate boxes down to ${n(f.regions?.screened)}`,
      ],
    },
    {
      id: 'validation', slug: 'validation', step: '04', col: 'span', kind: 'group',
      title: 'Accuracy check: does the method work?',
      lines: [
        'Redocked known crystal drugs + benchmarked 50 unseen IDH1-R132C inhibitors',
        'Ran 450-run 3-seed noise check to confirm top 100 is an unordered pool',
      ],
      out: '12.4× top-1% enrichment (consensus score) · pure Vina 0.0×',
    },
    {
      id: 'screen', slug: 'screening', step: '05', col: 'span',
      title: 'Docking screen & quality filters',
      lines: [
        `Docked all ${n(f.screen?.substances)} drugs across 3 pockets, ranked by consensus score`,
        'Filtered for PoseBusters geometry, allosteric pocket, ≥12 contacts & healthy-WT selectivity',
      ],
      out: `Output: ${n(f.screen?.shortlist)} shortlisted drugs (passed in full to Step 06)`,
    },
    {
      id: 'safety', slug: 'safety', step: '06', col: 'span',
      title: 'Child safety review (all 100 drugs, independent of rank)',
      lines: [
        `Checked all ${n(f.screen?.shortlist)} drugs on US FDA labels, EU EMA register & ${n(f.safety?.paediatricStudies)} paediatric trials`,
        'Identified drugs approved below age 12 suitable for chronic daily use without a black-box warning',
      ],
      out: `${n(f.safety?.withAgeUnder12)} FDA <12 y · ${n(f.report?.chronicPlausible)} chronic daily (no BBW)`,
    },
    {
      id: 'md', slug: 'md', step: '07', col: 'span',
      title: 'AI check (Boltz-2) & 25 ns water simulations (MD)',
      lines: [
        'Locked 22-drug cohort: 3 controls + 15 top oral (Step 05) + 4 paediatric <12 y (Step 06)',
        'Simulated each drug in warm salty water (~165k–191k atoms) for 25 ns on 8× RTX 4090',
      ],
      out: '15 / 22 stable in pocket · controls rescued · 2 false positives caught',
    },
    {
      id: 'report', slug: 'report', step: '08', col: 'span',
      title: 'Final candidates (three separate lenses)',
      lines: [
        'Binding & 25 ns MD + cartilage penetration + 10-year childhood dosing side by side',
        'Never merges safety and binding into one arbitrary score',
      ],
      out: 'Top blind oral MD-stable hits & 2 paediatric <12 y picks (amlodipine, valacyclovir)',
    },
  ]
}

export const EDGES = [
  ['protein', 'selection'],
  ['library', 'selection'],
  ['selection', 'answer'],
  ['answer', 'validation'],
  ['validation', 'screen'],
  ['screen', 'safety'],
  ['safety', 'md'],
  ['md', 'report'],
]
