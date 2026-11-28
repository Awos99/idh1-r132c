import FlowMap from '../components/FlowMap.jsx'
import Verdict from '../components/Verdict.jsx'

/*
  The home page: the whole study as one picture.

  It exists because the sidebar cannot carry an argument. A list of six
  folders says what was run; it cannot say that step 3 is a question, that the
  drug library is one of its inputs, or that "three regions" is the answer to
  it rather than a setting someone chose.
*/
export default function Overview({ onOpen, ready, facts }) {
  const f = facts || {}
  const num = (v, d = 0) => v == null ? '…' : Number(v).toFixed(d)
  return (
    <>
      <h1>How the screen was built</h1>
      <p className="lede">
        From {num(f.regions?.entries)} crystal structures and{' '}
        {f.library?.substances?.toLocaleString() ?? '…'} approved substances
        to a ranked hypothesis set. Click any step for its inputs, its analysis and
        what it concluded.
      </p>

      <Verdict label="The question this page answers first"
        figures={[
          { n: num(f.regions?.built), k: 'search regions built' },
          { n: num(f.regions?.screened), k: 'search regions screened' },
          { n: f.cost?.runs?.toLocaleString() ?? '…',
            k: 'site-region runs that implies' },
        ]}>
        <p>
          <strong>The calculations say to search in{' '}
            {num(f.regions?.screened)} regions, one sub-pocket per
            structure.</strong>{' '}
          {num(f.regions?.built)} were built and measured;{' '}
          {f.regions?.built != null && f.regions?.screened != null
            ? num(f.regions.built - f.regions.screened) : '…'} are not
          used, and step 03 accounts for every one of them.
        </p>
        <p>
          That reduction is a <strong>result, not a decision</strong>. Within a
          dimer the two copies of the pocket differ by{' '}
          {num(f.pocket?.within?.min, 2)} to {num(f.pocket?.within?.max, 2)} Å
          over the {num(f.pocket?.residues)} pocket-lining Cα, while the same
          copy across two structures differs by{' '}
          {num(f.pocket?.across?.min, 2)} to {num(f.pocket?.across?.max, 2)} Å,
          against a redocking accuracy of {num(f.redock?.accuracy?.min, 2)} to{' '}
          {num(f.redock?.accuracy?.max, 2)} Å. The copies differ by less than
          the method can resolve, so docking both asks one question twice; the
          structures differ by more, so all three are kept.
        </p>
        <p>
          One region covering the whole cleft was built as the alternative and
          tested on {num(f.merged?.compounds)} library compounds against a
          threshold set beforehand: it reproduced the small box for{' '}
          {num(f.merged?.agreed)} of them against a required{' '}
          {f.merged?.threshold != null ? num(f.merged.threshold * 100) : '…'}%, and was rejected.
        </p>
      </Verdict>

      <div className="band" style={{ marginTop: 28 }}>
        <span className="bnum">The study</span>
        <span className="brule" />
        <span className="bhint">dashed boxes are not built yet</span>
      </div>

      <FlowMap onOpen={onOpen} ready={ready} facts={facts} />
    </>
  )
}
