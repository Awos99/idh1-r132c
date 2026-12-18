import FlowMap from '../components/FlowMap.jsx'
import ProteinTrace from '../components/ProteinTrace.jsx'
import { names, count } from '../guide.js'

export default function Overview({ onOpen, ready, facts: f, guides }) {
  const age = f.safety.gateAge
  return (
    <>
      <section className="study-intro">
        <div>
          <div className="condition">Enchondromatosis (Ollier disease)</div>
          <h1>Which approved drugs might bind to IDH1 R132C, and what do we know about their safety in children under {age}?</h1>
          <p>In Ollier disease, growths of cartilage often appear during the first decade of life.
            They can bend or shorten growing bones and make movement difficult. Many of these
            growths contain an altered protein called IDH1 R132C.</p>
          <p>We reviewed {f.groups.approved_control.length} cancer medicines that block this protein.
            Their US labels <strong>did not cover children under {age}</strong>. We looked for other medicines
            that might bind to the protein and asked what their existing uses tell us about safety
            over years of growth.</p>
          {ready.has('receptors') && <a className="continue" href="#receptors">Start with the protein →</a>}
        </div>
        <a className="illustration" href="#receptors/structure">
          <ProteinTrace />
          <span className="inspect">Explore the protein in 3D ›</span>
        </a>
      </section>
      <section className="takeaway">
        <h2>Which drugs stood out for further research?</h2>
        <p>We screened {count(f.screen.substances)} drugs. Of the {f.screen.shortlist} we shortlisted,
          {' '}{f.safety.withAgeUnder12} had a US-approved use in children under {age}.
          We selected {f.report.chronicPlausible} of these for closer study of longer-term use.
          {' '}<strong>{names(f.trackA)}</strong> held their predicted positions in simulations.</p>
        <p>These are leads for laboratory testing. The simulations cannot tell us whether either
          drug blocks IDH1, reaches growing cartilage or is safe for long-term use in children with Ollier disease.</p>
        <a href="#report">Compare the candidates and their limitations →</a>
      </section>
      <h2 className="map-title">Follow the study in eight steps</h2>
      <p className="lede">Choose a step for the short explanation. Open any substep to explore the evidence.</p>
      <FlowMap onOpen={onOpen} ready={ready} facts={f} guides={guides} />
    </>
  )
}
