import { useState } from 'react'
import { ScreeningMDProduction, ScreeningBoltzSteered } from '../components/Phase1Panel.jsx'
import { StepConclusion } from '../components/StepFrame.jsx'

export default function MdStage({ stage, onOpen, ready, facts }) {
  const [tab, setTab] = useState('md')
  const { groups, md, boltz } = facts
  return <>
    <h1>{stage.title}</h1>
    <p className="lede">{stage.subtitle}</p>
    <details className="listing">
      <summary>How the {md.counts.total} simulation compounds were selected</summary>
      <p>The cohort was fixed before simulation. Oral candidates were selected by consensus
        rank without access to the paediatric assessment. Selection required at least one
        hydrogen bond, no PAINS alert, no withdrawal and no depot formulation.</p>
      {Object.entries({
        approved_control: 'Approved controls',
        primary_blind_go2: 'Blind oral candidates',
        secondary_paediatric_sub12: 'Tier 1 paediatric candidates',
      }).map(([id, name]) => <p key={id}><b>{name} ({groups[id].length})</b> · {groups[id].map(c =>
        `${c.pref_name} (#${c.consensus_site_rank})`).join(', ')}</p>)}
    </details>
    <div className="tabs">
      <button className={tab === 'md' ? 'tab active' : 'tab'} onClick={() => setTab('md')}>
        {md.protocol.production_ns} ns MD ({md.counts.total})
      </button>
      <button className={tab === 'ai' ? 'tab active' : 'tab'} onClick={() => setTab('ai')}>
        Steered Boltz-2 ({boltz.n})
      </button>
    </div>
    {tab === 'md' ? <ScreeningMDProduction facts={facts}/> : <ScreeningBoltzSteered facts={facts}/>}
    <StepConclusion headline={`${md.counts.stable} stable poses include ${facts.trackA.length} Tier 1 candidates and ${facts.trackB.length} blind oral candidates.`}
      next={{ step: '08', slug: 'report', title: 'Final candidates', ready: ready.has('report') }} onOpen={onOpen}>
      <p>A single trajectory tests the persistence of a predicted pose. Inhibition, exposure
        in cartilage and long-term paediatric safety remain open questions.</p>
    </StepConclusion>
  </>
}
