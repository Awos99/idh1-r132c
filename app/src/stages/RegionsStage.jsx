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

      <RegionEvidence facts={facts} />

      {f.placement && (
        <div className="card">
          <div className="k-head">How many docking runs that is</div>
          <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
            Not three runs per record. A molecule longer than a region&rsquo;s
            side cannot be enclosed by it in any orientation that leaves the
            search anything to do, so it is skipped for that region. The rule
            is applied at docking, not to the library: a compound excluded
            from one region is still screened in the others.
          </p>
          <table>
            <thead>
              <tr><th>Region</th><th className="num">Side</th>
                <th className="num">Records that fit</th>
                <th className="num">Too long</th></tr>
            </thead>
            <tbody>
              {f.placement.regions.map((r) => (
                <tr key={r.entry + r.region}>
                  <td>{r.entry} · {r.region}</td>
                  <td className="num">{r.side.toFixed(2)} Å</td>
                  <td className="num">{r.placeable.toLocaleString()}</td>
                  <td className="num" style={{ color: 'var(--warn)' }}>
                    {r.excluded} ({r.excludedPct}%)
                  </td>
                </tr>
              ))}
              <tr style={{ fontWeight: 600 }}>
                <td style={{ borderTop: '2px solid var(--rule-strong)' }}>
                  The screen
                </td>
                <td style={{ borderTop: '2px solid var(--rule-strong)' }} />
                <td className="num"
                  style={{ borderTop: '2px solid var(--rule-strong)' }}>
                  {f.placement.runs.toLocaleString()} runs
                </td>
                <td className="num"
                  style={{ borderTop: '2px solid var(--rule-strong)' }}>
                  {(f.placement.runsIfUnfiltered - f.placement.runs)
                    .toLocaleString()} avoided
                </td>
              </tr>
            </tbody>
          </table>
          <Verdict label="Conclusion · the size of the screen"
            figures={[
              { n: f.placement.runs.toLocaleString(), k: 'docking runs' },
              { n: f.placement.inEveryRegion.toLocaleString(),
                k: 'records screened in all three regions' },
              { n: String(f.placement.inNoRegion),
                k: 'records that fit no region, so are not screened' },
            ]}>
            <p>
              <strong>{f.placement.runs.toLocaleString()} runs, not{' '}
                {f.placement.runsIfUnfiltered.toLocaleString()}.</strong> The
              saving is small, about{' '}
              {(((f.placement.runsIfUnfiltered - f.placement.runs)
                / f.placement.runsIfUnfiltered) * 100).toFixed(1)}%, and that
              is not why the rule exists. It exists because a pose that fits
              only along one diagonal is scored against poses that had room to
              move, and ranking the two together is comparing unlike things.
            </p>
            {f.placement.inNoRegion > 0 && (
              <p>
                <strong>{f.placement.inNoRegion} records fit none of the three
                  regions.</strong> They are in the library and are not
                screened, which is a limit on coverage rather than a filter on
                drug-likeness, and the screen has to say so.
              </p>
            )}
          </Verdict>
        </div>
      )}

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
          { n: f.placement?.runs?.toLocaleString() ?? '…',
            k: `docking runs, down from ${f.cost?.runsIfAllRegions?.toLocaleString() ?? '…'}` },
          { n: `~${f.cost?.gpuHours?.toLocaleString() ?? '…'} h`,
            k: 'GPU time that implies' },
        ]}
        next={{ step: '04', slug: 'validation', title: 'Accuracy check',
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
        {f.placement && (
          <p>
            <strong>That makes the screen{' '}
              {f.placement.runs.toLocaleString()} docking runs</strong>, not{' '}
            {f.placement.runsIfUnfiltered.toLocaleString()}: a compound longer
            than a region&rsquo;s side is skipped for that region, since a
            pose that fits only along one diagonal has no room left to search.
            {f.placement.inNoRegion > 0 && <> {f.placement.inNoRegion} records
              fit none of the three and are not screened at all.</>}
          </p>
        )}
      </StepConclusion>
    </>
  )
}
