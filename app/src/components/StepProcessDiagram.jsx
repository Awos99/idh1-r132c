/*
  Visual horizontal mini-flowchart rendered at the top of every pipeline step
  (Steps 01–07) so any reader immediately sees what was done in that step,
  in order, before diving into the tables and charts below.
*/

const STEP_FLOWS = {
  receptors: {
    summary: 'Prepared three mutant IDH1 crystal structures at intracellular cartilage pH (7.1) and mapped all 12 candidate binding boxes around the allosteric dimer-interface pocket.',
    nodes: [
      { kind: 'in', title: '3 Crystal Structures', sub: '6IO0 (R132C) · 6U4J & 8T7O (R132H)' },
      { kind: 'proc', title: 'Clean & Protonate', sub: 'Remove waters, keep cofactor, pH 7.1' },
      { kind: 'proc', title: 'Define Pocket Boxes', sub: 'Aligned to crystal ligands & Arg119/Trp124' },
      { kind: 'out', title: '12 Candidate Regions', sub: '3 prepared dimers ready for selection' },
    ],
  },
  library: {
    summary: 'Built a dockable 3D library of all globally approved small-molecule medicines from ChEMBL 37 without drug-likeness bias, retaining only structural exclusions.',
    nodes: [
      { kind: 'in', title: '4,225 ChEMBL Drugs', sub: 'Approved anywhere (max_phase = 4)' },
      { kind: 'proc', title: 'Structural Clean-up', sub: 'Drop biologics/inorganics, strip salts' },
      { kind: 'proc', title: 'pH 7.1 & Isomers', sub: 'Dimorphite-DL protonation + stereo' },
      { kind: 'proc', title: '3D Conformer Build', sub: 'RDKit ETKDGv3 + MMFF94 (120 s cap)' },
      { kind: 'out', title: '2,066 Drugs Ready', sub: '5,407 dockable 3D forms (98.9% built)' },
    ],
  },
  regions: {
    summary: 'Proved quantitatively that searching 1 pocket copy per crystal structure (3 regions) is as informative as searching all 12, avoiding 4× redundant GPU work.',
    nodes: [
      { kind: 'in', title: '12 Candidate Boxes', sub: 'Both dimer copies + merged clefts' },
      { kind: 'proc', title: 'Dimer Symmetry Test', sub: 'Copy A vs B differ < redocking noise' },
      { kind: 'proc', title: 'Merged-Box Test', sub: '20 drugs tested; merged box rejected' },
      { kind: 'out', title: '3 Regions Selected', sub: '6IO0 A · 6U4J A · 8T7O X' },
    ],
  },
  validation: {
    summary: 'Verified docking accuracy three ways: redocking known crystal ligands, benchmarking 50 unseen R132C inhibitors against 571 negatives, and measuring 3-seed random search noise.',
    nodes: [
      { kind: 'in', title: '3 Crystal Controls', sub: 'Redocking accuracy + cost vs MM-GBSA/AI' },
      { kind: 'proc', title: 'ChEMBL Benchmark', sub: '50 R132C actives vs 75 inactives + 496 drugs' },
      { kind: 'proc', title: '3-Seed Noise Check', sub: '50 drugs × 3 pockets × 3 seeds (450 runs)' },
      { kind: 'out', title: 'Consensus Score Won', sub: '12.4× top-1% lift · Top 100 = pool' },
    ],
  },
  screening: {
    summary: 'Docked all 2,066 approved drugs across the 3 validated pockets, checked healthy wild-type enzyme selectivity, and filtered down to an official 100-drug shortlist passed in full to Step 06.',
    nodes: [
      { kind: 'in', title: '15,190 Docking Runs', sub: '2,066 drugs × 3 pockets (consensus)' },
      { kind: 'proc', title: 'PoseBusters & Pocket', sub: 'Valid geometry + allosteric + ≥12 contacts' },
      { kind: 'proc', title: 'Healthy WT Check', sub: '1T0L counter-docking (+14.9 kcal/mol clash)' },
      { kind: 'out', title: '100 Shortlisted Drugs', sub: 'Full pool passed independently to Step 06' },
    ],
  },
  safety: {
    summary: 'Independently profiled all 100 shortlisted drugs from Step 05 on childhood regulatory approval and clinical-trial exposure across US FDA, EU EMA, and ClinicalTrials.gov without altering binding rank.',
    nodes: [
      { kind: 'in', title: 'All 100 Shortlisted', sub: 'Output of Step 05 (blind to rank)' },
      { kind: 'proc', title: 'US FDA Labels', sub: '72 matched · minimum approved age' },
      { kind: 'proc', title: 'EU EMA & Trials', sub: '44 EMA matched + custom <18 age audit' },
      { kind: 'out', title: '20 FDA <12 y (4 Chronic)', sub: '19 with trials · 4 chronic daily, no BBW' },
    ],
  },
  md: {
    summary: 'Assembled a locked 22-drug focus cohort from Step 05 (3 controls + 15 top clean oral) and Step 06 (4 chronic-daily paediatric <12 y drugs), then tested them with steered Boltz-2 AI co-folding and 25 ns explicit-solvent water MD.',
    nodes: [
      { kind: 'in', title: '22-Drug Focus Cohort', sub: '3 controls + 15 oral (05) + 4 paed <12 y (06)' },
      { kind: 'proc', title: 'Steered Boltz-2 AI', sub: '23/23 allosteric & valid; missed ivosidenib' },
      { kind: 'proc', title: '25 ns Water MD', sub: 'OpenMM 8.6 CUDA · ~165k–191k atoms' },
      { kind: 'out', title: '15 / 22 MD Stable', sub: 'Controls rescued · 2 false positives caught' },
    ],
  },
  report: {
    summary: 'Brought docking + 25 ns MD stability (Steps 05 & 07), growth-plate cartilage properties (pH 7.1), and 10-year childhood daily dosing suitability (Step 06) side by side without ever merging them into one arbitrary score.',
    nodes: [
      { kind: 'in', title: 'All 3 Axes Combined', sub: '100 shortlisted · 22 MD · 20 FDA <12 y' },
      { kind: 'proc', title: 'Childhood <12 y Lens', sub: '20 FDA <12 y → 19 trials → 4 chronic (no BBW)' },
      { kind: 'proc', title: '25 ns MD Filter', sub: 'Confirms which candidates stay locked in water' },
      { kind: 'out', title: '2 MD-Stable Picks', sub: 'Amlodipine (6+ y) & Valacyclovir (2+ y)' },
    ],
  },
}

const KIND_STYLE = {
  in: {
    bg: 'var(--surface-tint)',
    border: 'var(--rule-strong)',
    badgeBg: '#475569',
    badge: 'INPUT',
  },
  proc: {
    bg: 'var(--accent-soft)',
    border: 'color-mix(in srgb, var(--accent) 45%, transparent)',
    badgeBg: '#1d4ed8',
    badge: 'PROCESS',
  },
  out: {
    bg: 'var(--good-soft)',
    border: 'var(--good)',
    badgeBg: '#0f766e',
    badge: 'RESULT',
  },
}

export default function StepProcessDiagram({ slug, stepNumber }) {
  const flow = STEP_FLOWS[slug]
  if (!flow) return null

  return (
    <div className="card" style={{ marginBottom: 20, padding: '14px 16px' }}>
      <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'baseline', flexWrap: 'wrap', gap: 6, marginBottom: 8 }}>
        <span className="k-head" style={{ color: 'var(--accent)' }}>
          Step {stepNumber} process overview — what was done here
        </span>
      </div>
      <p style={{ margin: '0 0 12px', fontSize: 13, color: 'var(--ink-soft)', lineHeight: 1.5 }}>
        {flow.summary}
      </p>

      <div style={{
        display: 'flex',
        flexWrap: 'wrap',
        alignItems: 'stretch',
        gap: 8,
      }}>
        {flow.nodes.map((node, i) => {
          const st = KIND_STYLE[node.kind] || KIND_STYLE.proc
          return (
            <div key={node.title} style={{ display: 'flex', alignItems: 'center', flex: '1 1 145px', minWidth: 140 }}>
              <div style={{
                flex: 1,
                height: '100%',
                background: st.bg,
                border: `1.5px solid ${st.border}`,
                borderRadius: 9,
                padding: '9px 11px',
                display: 'flex',
                flexDirection: 'column',
                justifyContent: 'space-between',
              }}>
                <div>
                  <span style={{
                    display: 'inline-block',
                    fontSize: 9.5,
                    fontWeight: 700,
                    letterSpacing: '0.07em',
                    color: '#fff',
                    background: st.badgeBg,
                    padding: '1px 6px',
                    borderRadius: 999,
                    marginBottom: 5,
                  }}>
                    {st.badge}
                  </span>
                  <div style={{ fontSize: 12.5, fontWeight: 700, color: 'var(--ink)', lineHeight: 1.25 }}>
                    {node.title}
                  </div>
                </div>
                <div style={{ fontSize: 11, color: 'var(--ink-soft)', marginTop: 4, lineHeight: 1.35 }}>
                  {node.sub}
                </div>
              </div>
              {i < flow.nodes.length - 1 && (
                <div
                  aria-hidden="true"
                  style={{
                    padding: '0 2px 0 6px',
                    color: 'var(--ink-faint)',
                    fontSize: 16,
                    fontWeight: 700,
                    flexShrink: 0,
                  }}
                >
                  →
                </div>
              )}
            </div>
          )
        })}
      </div>
    </div>
  )
}
