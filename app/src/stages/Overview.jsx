import FlowMap from '../components/FlowMap.jsx'

export default function Overview({ onOpen, ready, facts: f }) {
  return (
    <>
      <h1>Screening approved drugs for enchondromatosis</h1>
      <p className="lede">Which drugs merit experimental testing against mutant IDH1 R132C?
        Explore predicted binding, pose stability, properties relevant to cartilage transport
        and evidence for use in children.</p>
      <section className="finding">
        <h2>Paediatric research hypotheses</h2>
        <p><strong>{f.trackA.map(c => c.pref_name[0] + c.pref_name.slice(1).toLowerCase()).join(' and ')}</strong> met the Tier 1
          evidence criteria and retained stable simulated poses. Neither efficacy nor long-term
          safety for enchondromatosis has been established.</p>
        <button className="backlink" onClick={() => onOpen('report')}>Compare both tracks →</button>
      </section>
      <h2>Follow the evidence</h2>
      <FlowMap onOpen={onOpen} ready={ready} facts={f} />
    </>
  )
}
