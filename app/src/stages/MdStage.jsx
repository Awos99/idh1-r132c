import { ScreeningMDProduction, ScreeningBoltzSteered } from '../components/Phase1Panel.jsx'
import { StepConclusion } from '../components/StepFrame.jsx'

export default function MdStage({ part, facts }) {
  const tab = part
  const { groups, md } = facts
  return <>
    {tab === 'selection' && <section className="card">
      <h2>Which drugs went into the simulations?</h2>
      <p>We could simulate only a small group in water. We included every Tier 1 drug,
        then used the binding ranking to choose a separate group of oral medicines.
        For that group, we required a directional contact called a hydrogen bond and
        excluded withdrawn drugs, slow-release depot formulations and molecules
        flagged for potentially misleading test results (PAINS).</p>
      {Object.entries({
        approved_control: 'Approved controls',
        primary_blind_go2: 'Oral drugs selected independently of paediatric evidence',
        secondary_paediatric_sub12: 'Tier 1 paediatric candidates',
      }).map(([id, name]) => <p key={id}><b>{name} ({groups[id].length})</b> · {groups[id].map(c =>
        `${c.pref_name} (#${c.consensus_site_rank})`).join(', ')}</p>)}
    </section>}
    {tab === 'movement' && <ScreeningMDProduction facts={facts}/>}
    {tab === 'ai' && <ScreeningBoltzSteered facts={facts}/>}
    <StepConclusion headline={`${md.counts.stable} stable poses include ${facts.trackA.length} Tier 1 candidates and ${facts.trackB.length} independently selected oral candidates.`}>
      <p>A single trajectory tests the persistence of a predicted pose. Inhibition, exposure
        in cartilage and long-term paediatric safety remain open questions.</p>
    </StepConclusion>
  </>
}
