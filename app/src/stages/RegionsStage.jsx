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
export default function RegionsStage({ stage, onOpen, ready, facts }) {
  const f = facts || {}
  const num = (v, d = 0) => v == null ? '…' : Number(v).toFixed(d)
  const axis = (f.axisRegions || []).filter((a) => !a.native)
  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: num(f.regions?.built), k: 'candidate regions, from step 01' },
        { n: num(f.regions?.entries), k: 'structures they were built on' },
        { n: num(f.merged?.compounds),
          k: 'library compounds, size-stratified, from step 02' },
        { n: num(f.redock?.copies), k: 'deposited ligands with a known answer' },
      ]}>
        <p>
          The twelve regions are three per structure (two copies of the
          Arg119 sub-pocket, plus the position ivosidenib occupies on the
          two-fold axis) and a fourth, M, that is their union. Keeping all of
          them costs twelve docking runs per compound.
        </p>
      </Inputs>

      <Band hint="two questions, each settled by measurement">Analysis</Band>

      <RegionEvidence />

      <Verdict kind="limit" label="What this decision leaves uncovered">
        <p>
          The axis site is sampled in <strong>one receptor conformation
            only</strong>, and that conformation carries R132H rather than the
          R132C this work targets. Its counterparts in the other two
          structures were built and measured, but a transplanted centre put
          residue 132 nearer, the box rule shrank accordingly, and they
          excluded{' '}
          {axis.map((a) => `${num(a.excludedPct, 1)}%`).join(' and ') || '…'}{' '}
          of the library before any docking ({axis.map((a) =>
            `${a.entry} at ${num(a.side, 2)} Å`).join(', ')}). A region that
          excludes a third of the library is a sieve, not a search region.
        </p>
      </Verdict>

      <StepConclusion
        headline={`The screen searches ${num(f.regions?.screened)} regions, `
          + `not ${num(f.regions?.built)}: one sub-pocket in each structure.`}
        figures={[
          { n: `${num(f.regions?.built)} → ${num(f.regions?.screened)}`,
            k: 'regions built, regions screened' },
          { n: f.cost?.runs?.toLocaleString() ?? '…',
            k: `site-region runs, down from ${f.cost?.runsIfAllRegions?.toLocaleString() ?? '…'}` },
          { n: `~${f.cost?.gpuHours?.toLocaleString() ?? '…'} h`,
            k: 'GPU time that implies' },
        ]}
        next={{ step: '04', slug: 'validation', title: 'Does it work',
                ready: ready?.has('validation') }}
        onOpen={onOpen}>
        <p>
          <strong>{(f.regions?.list || []).join(' · ')}.</strong> The two copies of the
          pocket inside one structure are closer to each other than redocking
          can resolve, so only one of them is needed. The same pocket in two
          different structures is not, so all three structures are kept.
        </p>
        <p>
          One region covering the whole cleft was built as the alternative and
          failed the test set for it beforehand, agreeing with the small box
          for {num(f.merged?.agreed)} of {num(f.merged?.compounds)} library
          compounds against a threshold of{' '}
          {num((f.merged?.threshold ?? 0) * 100)}%.
        </p>
      </StepConclusion>
    </>
  )
}
