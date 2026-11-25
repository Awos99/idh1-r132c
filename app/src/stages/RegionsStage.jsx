import RegionEvidence from './RegionEvidence.jsx'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'

/*
  Step 3: choosing where to search.

  This was a tab inside Validation, which put the study's central reduction,
  twelve candidate regions down to three, under a heading about redocking. It
  is its own experiment: it has its own inputs (the candidate regions, and a
  sample of the drug library), its own thresholds fixed before the numbers
  existed, and its own conclusion, which every later stage depends on.

  The evidence itself is unchanged; only where it lives and how it is framed.
*/
export default function RegionsStage({ stage, onOpen, ready }) {
  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: '12', k: 'candidate regions, from step 01' },
        { n: '3', k: 'structures they were built on' },
        { n: '20', k: 'library compounds, size-stratified, from step 02' },
        { n: '5', k: 'deposited ligands with a known answer' },
      ]} />

      <Band hint="two questions, each settled by measurement">Analysis</Band>
      <p className="note" style={{ marginTop: 0 }}>
        The twelve regions are three per structure (two copies of the
        Arg119 sub-pocket, plus the position ivosidenib occupies on the
        two-fold axis) and a fourth, M, that is their union. Twelve docking
        runs per compound is the cost if all are kept. Two questions decide
        how many are really needed, and both are answered by running the
        experiment rather than by argument.
      </p>

      <RegionEvidence />

      <Verdict kind="limit" label="What this decision leaves uncovered">
        <p>
          The axis site is sampled in <strong>one receptor conformation
            only</strong>, and that conformation carries R132H rather than the
          R132C this work targets. Its counterparts in the other two
          structures were built and measured, but a transplanted centre put
          residue 132 nearer, the box rule shrank accordingly, and they
          excluded 15% and 32% of the library before any docking. A region
          that excludes a third of the library is a sieve, not a search
          region.
        </p>
      </Verdict>

      <StepConclusion
        headline="The screen searches three regions, not twelve: one sub-pocket in each structure."
        figures={[
          { n: '12 → 3', k: 'regions built, regions screened' },
          { n: '16,143', k: 'site-region runs, down from 64,572' },
          { n: '~133 h', k: 'GPU time that implies' },
        ]}
        next={{ step: '04', slug: 'validation', title: 'Does it work',
                ready: ready?.has('validation') }}
        onOpen={onOpen}>
        <p>
          <strong>6IO0 A · 6U4J A · 8T7O X.</strong> The two copies of the
          pocket inside one structure are closer to each other than redocking
          can resolve, so only one of them is needed. The same pocket in two
          different structures is not, so all three structures are kept.
        </p>
        <p>
          One region covering the whole cleft was built as the alternative and
          failed the test set for it beforehand, agreeing with the small box
          for 3 of 20 library compounds against a threshold of 80%.
        </p>
      </StepConclusion>
    </>
  )
}
