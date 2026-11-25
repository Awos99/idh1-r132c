import RegionEvidence from './RegionEvidence.jsx'
import { Band, Inputs } from '../components/StepFrame.jsx'

/*
  Step 3: choosing where to search.

  This was a tab inside Validation, which put the study's central reduction,
  twelve candidate regions down to three, under a heading about redocking. It
  is its own experiment: it has its own inputs (the candidate regions, and a
  sample of the drug library), its own thresholds fixed before the numbers
  existed, and its own conclusion, which every later stage depends on.

  The evidence itself is unchanged; only where it lives and how it is framed.
*/
export default function RegionsStage({ stage }) {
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
    </>
  )
}
