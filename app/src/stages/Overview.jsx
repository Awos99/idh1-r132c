import FlowMap from '../components/FlowMap.jsx'
import Verdict from '../components/Verdict.jsx'

/*
  The home page: the whole study as one picture.

  It exists because the sidebar cannot carry an argument. A list of six
  folders says what was run; it cannot say that step 3 is a question, that the
  drug library is one of its inputs, or that "three regions" is the answer to
  it rather than a setting someone chose.
*/
export default function Overview({ onOpen, ready }) {
  return (
    <>
      <h1>How the screen was built</h1>
      <p className="lede">
        From three crystal structures and about 3,300 approved drugs to a
        ranked hypothesis set. Click any step for its inputs, its analysis and
        what it concluded.
      </p>

      <Verdict label="The question this page answers first"
        figures={[
          { n: '12', k: 'search regions built' },
          { n: '3', k: 'search regions screened' },
          { n: '16,143', k: 'site-region runs that implies' },
        ]}>
        <p>
          <strong>The calculations say to search in three regions, one
            sub-pocket per structure.</strong> Twelve were built and measured;
          nine are not used, and each one says why on its own card.
        </p>
        <p>
          That reduction is a <strong>result, not a decision</strong>. Within a
          dimer the two copies of the pocket differ by 0.78 to 1.07 Å over the
          pocket-lining Cα, while the same copy across two structures differs
          by 2.10 to 2.66 Å, against a redocking accuracy of 0.23 to 1.05 Å.
          The copies differ by less than the method can resolve, so docking
          both asks one question twice; the structures differ by more, so all
          three are kept. One region covering the whole cleft was built as the
          alternative and tested on 20 library compounds against a threshold
          set beforehand: it reproduced the small box for 3 of them, and was
          rejected.
        </p>
      </Verdict>

      <div className="band" style={{ marginTop: 28 }}>
        <span className="bnum">The study</span>
        <span className="brule" />
        <span className="bhint">dashed boxes are not built yet</span>
      </div>

      <FlowMap onOpen={onOpen} ready={ready} />
    </>
  )
}
