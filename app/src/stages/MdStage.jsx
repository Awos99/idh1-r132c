import { useState } from 'react'
import { ScreeningMDProduction, ScreeningBoltzSteered } from '../components/Phase1Panel.jsx'
import { StepConclusion } from '../components/StepFrame.jsx'

/*
  Step 07: Deep physics & AI validation on the locked 22-drug focus cohort
  assembled from Step 05 (3 controls + 15 top blind oral) and Step 06
  (4 chronic-daily paediatric <12 y drugs without a black-box warning).
*/
export default function MdStage({ stage, onOpen, ready }) {
  const [tab, setTab] = useState('md')

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

      <div className="tabs" style={{ marginBottom: 18 }}>
        <button
          className={`tab ${tab === 'md' ? 'active' : ''}`}
          onClick={() => setTab('md')}
        >
          1 · 25 ns Water MD (22 drugs)
        </button>
        <button
          className={`tab ${tab === 'boltz' ? 'active' : ''}`}
          onClick={() => setTab('boltz')}
        >
          2 · AI Structure Check (Boltz-2, 23 drugs)
        </button>
      </div>

      {tab === 'md' && <ScreeningMDProduction />}
      {tab === 'boltz' && <ScreeningBoltzSteered />}

      <StepConclusion
        headline="15 of the 22 focus drugs stayed stably locked in the allosteric pocket across 25 ns in warm salty water, rescuing both major approved controls (olutasidenib and ivosidenib) and catching 2 unstable false positives."
        figures={[
          { n: '22', k: 'locked cohort (3 controls + 15 oral + 4 paed <12 y)' },
          { n: '15 / 22', k: 'confirmed MD stable (≤2.5 Å)' },
          { n: '2 / 22', k: 'unstable (>4 Å — primaquine, famotidine)' },
          { n: '2 / 4', k: 'paediatric <12 y chronic-daily drugs MD stable' },
        ]}
        next={{ step: '08', slug: 'report', title: 'Final candidates', ready: ready?.has('report') }}
        onOpen={onOpen}
      >
        <p>
          Full 25 ns explicit-solvent Molecular Dynamics proved far more reliable than
          single-point AI co-folding (Boltz-2 mis-ranked the FDA-approved drug ivosidenib
          last even when guided into its own crystal pocket, whereas water MD cleanly
          validated ivosidenib at 2.12 Å and −47.6 kcal/mol). All 22 portable simulation
          checkpoints are archived locally for optional 50 ns continuation.
        </p>
      </StepConclusion>
    </>
  )
}
