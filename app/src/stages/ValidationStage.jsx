import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'
import Modal from '../components/Modal.jsx'

const CRYSTAL = '#1F4E79'   // the deposited answer
const POSE_OK = '#2A9D8F'   // a pose within the threshold
const POSE_BAD = '#C62828'  // a pose outside it

/**
 * Crystal pose and docked poses, overlaid in the deposited frame.
 *
 * Both are already in that frame: the poses were carried out of their
 * region's rotated frame by the pipeline before anything was measured. The
 * viewer draws what was measured, so what you see and what the RMSD column
 * says are the same thing.
 */
function PoseView({ result, shownRanks, threshold, posesFile }) {
  const host = useRef(null)
  const viewer = useRef(null)
  const [state, setState] = useState('loading')

  useEffect(() => {
    if (!host.current || !result) return
    if (!viewer.current) {
      viewer.current = $3Dmol.createViewer(host.current, {
        backgroundColor: 'white', antialias: true,
      })
    }
    const v = viewer.current
    let cancelled = false
    setState('loading')

    const want = [result.files.crystal, posesFile].filter(Boolean)
    Promise.all(want.map((f) => fetch(`/data/validation/${f}`).then((r) => r.text())))
      .then(([crystalSdf, posesSdf]) => {
        if (cancelled) return
        v.clear()

        v.addModel(crystalSdf, 'sdf')
        v.setStyle({ model: 0 }, { stick: { radius: 0.22, color: CRYSTAL } })

        if (posesSdf) {
          // One model per pose, so each can be shown or hidden on its own.
          const blocks = posesSdf.split('$$$$').filter((b) => b.trim())
          blocks.forEach((b, i) => {
            const rank = i + 1
            if (!shownRanks.includes(rank)) return
            const rec = result.allPosesShown?.[i]
            const good = rec && rec.rmsd_A <= threshold
            v.addModel(b + '$$$$\n', 'sdf')
            v.setStyle({ model: -1 }, {
              stick: { radius: 0.13, color: good ? POSE_OK : POSE_BAD },
            })
          })
        }

        v.zoomTo({ model: 0 })
        v.render()
        setState('ready')
      })
      .catch(() => setState('error'))

    return () => { cancelled = true }
  }, [result?.copy, posesFile, shownRanks.join(','), threshold])

  useEffect(() => {
    if (!host.current) return
    const ro = new ResizeObserver(() => {
      if (viewer.current) { viewer.current.resize(); viewer.current.render() }
    })
    ro.observe(host.current)
    return () => ro.disconnect()
  }, [])

  return (
    <div className="viewer" style={{ height: 440 }}>
      <div ref={host} style={{ position: 'absolute', inset: 0 }} />
      {state === 'loading' && <div className="viewer-empty">Loading poses…</div>}
      {state === 'error' && <div className="viewer-empty">Could not load poses.</div>}
    </div>
  )
}

function WhatThisMeans({ data, onClose }) {
  const failed = data.results.filter((r) => !r.passed)
  return (
    <Modal title="What redocking tests, and what it does not"
      subtitle="Chapter 3.4" onClose={onClose}>
      <p>
        Every ligand here is one whose answer is already known: it was
        crystallised in this very structure. The protocol is given a{' '}
        <strong>freshly built conformer</strong>, with the crystal coordinates
        withheld, and asked to put it back. The deposited pose is then the
        reference.
      </p>
      <h3>Why the rank is reported, not just the RMSD</h3>
      <p>
        gnina returns {data.settings.numModes} poses. Finding a correct one
        somewhere in that list is not the same as finding it: in a screen,
        nothing tells you which rank to read, so only the top pose is
        actionable. A protocol that succeeds at rank 7 has not succeeded.
        All four passes here are at <strong>rank 1</strong>.
      </p>
      <h3>What it does not test</h3>
      <p>
        That the protocol can place a compound it has already seen says
        nothing about whether a <em>score</em> separates binders from
        non-binders. Redocking bounds the geometry only. Ranking is a
        different question and needs a different experiment.
      </p>
      <p>
        It is also the easiest case there is. The receptor is the one this
        ligand induced, so its side chains are already arranged for it. A
        library compound meets a pocket shaped for something else, which is
        why three structures are carried rather than one.
      </p>
      {failed.length > 0 && (
        <>
          <h3>The failure is the useful part</h3>
          <p>
            {failed.map((f) => f.drug).join(', ')} is not reproduced, and{' '}
            <strong>how</strong> it fails matters more than that it does. All{' '}
            {failed[0].nPoses} poses are wrong, so the correct pose was never
            sampled: this is a search failure, not a ranking one. And the
            scoring cannot tell. Every pose scores around{' '}
            {failed[0].vina?.toFixed(1)} kcal/mol with CNN scores near{' '}
            {failed[0].cnnScore?.toFixed(2)}, indistinguishable from the four
            that are correct.
          </p>
          <p>
            <strong>Nothing would flag this on an unknown compound.</strong>{' '}
            That is the reason to measure it on known ones, and it bounds what
            the screen may claim: a compound binding the way ivosidenib binds
            could be missed, and would be missed silently.
          </p>
          <h3>More sampling moved the problem, it did not solve it</h3>
          <p>
            At exhaustiveness 64 the search <em>does</em> find a near-native
            pose, 1.87 Å, where at 8 the best of nine was 3.49 Å. So the
            original diagnosis was right as far as it went: 8 was
            undersampling.
          </p>
          <p>
            But that pose is ranked <strong>fifth</strong>. The scoring puts a
            4.15 Å pose first, by 0.21 kcal/mol of Vina score and 0.025 of CNN
            score. The failure is therefore not sampling but{' '}
            <strong>discrimination</strong>: the correct answer is in the list
            and the scoring function cannot tell it from four wrong ones.
            Spending more search does not fix that, and the top pose is
            identical at both settings, so this is a stable preference rather
            than noise.
          </p>
          <p>
            What it means for the screen: ranking on the top pose alone will
            miss compounds that bind the way ivosidenib binds. Carrying
            several poses per compound into the pose rule costs nothing extra
            in docking, since they are already computed, and is the obvious
            response.
          </p>
        </>
      )}
      <h3>Settings</h3>
      <table>
        <tbody>
          <tr><td>Exhaustiveness</td><td className="num">{data.settings.exhaustiveness}</td></tr>
          <tr><td>Poses per run</td><td className="num">{data.settings.numModes}</td></tr>
          <tr><td>CNN scoring</td><td className="num">{data.settings.cnn}</td></tr>
          <tr><td>Receptor protonation</td><td className="num">PROPKA at pH {data.settings.ph}</td></tr>
          <tr><td>Waters</td><td className="num">{data.settings.watersKept ? 'kept' : 'discarded'}</td></tr>
          <tr><td>Cofactor</td><td className="num">{data.settings.cofactorKept ? 'kept' : 'discarded'}</td></tr>
        </tbody>
      </table>
    </Modal>
  )
}

export default function ValidationStage({ stage }) {
  const [data, setData] = useState(null)
  const [selected, setSelected] = useState(0)
  const [shownRanks, setShownRanks] = useState([1])
  const [variant, setVariant] = useState('base')
  const [open, setOpen] = useState(false)

  useEffect(() => {
    fetch('/data/validation/validation.json')
      .then((r) => r.json())
      .then(setData)
      .catch(() => setData({ results: [] }))
  }, [])

  if (!data) return <p className="muted">Loading…</p>
  if (!data.results.length) return <p className="muted">No validation results yet.</p>

  const r = data.results[selected]
  const rerun = variant === 'base' ? null
    : r.reruns?.find((x) => String(x.exhaustiveness) === variant)
  const poses = rerun ? rerun.allPoses : r.allPoses
  const posesFile = rerun ? rerun.poses : r.files.poses
  const shownResult = { ...r, allPosesShown: poses }
  const passed = data.results.filter((x) => x.passed).length
  const meanTime = data.timings?.length
    ? data.timings.reduce((a, t) => a + t.seconds, 0) / data.timings.length
    : null

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">Redocking the deposited ligands · Chapter {stage.chapter}</p>

      <div className="stats">
        <button className="card stat" onClick={() => setOpen(true)}>
          <div className="n">{passed} / {data.results.length}</div>
          <div className="k">reproduced within {data.threshold} Å</div>
          <div className="stat-more">What this tests →</div>
        </button>
        <div className="card stat">
          <div className="n">
            {data.results.filter((x) => x.firstRank === 1).length}
          </div>
          <div className="k">correct at rank 1, not merely present</div>
        </div>
        <div className="card stat">
          <div className="n">
            {Math.min(...data.results.map((x) => x.topPoseRmsd)).toFixed(2)} Å
          </div>
          <div className="k">best top-pose RMSD</div>
        </div>
        {meanTime && (
          <div className="card stat">
            <div className="n">{meanTime.toFixed(0)} s</div>
            <div className="k">
              mean per run · {(data.siteRegionRuns * meanTime / 3600).toFixed(0)}{' '}
              GPU-hours for the full screen
            </div>
          </div>
        )}
      </div>

      {open && <WhatThisMeans data={data} onClose={() => setOpen(false)} />}

      <table style={{ marginBottom: 18 }}>
        <thead>
          <tr>
            <th>Structure</th><th>Drug</th><th>Region</th>
            <th className="num">Input shape</th>
            <th className="num">Top pose</th>
            <th className="num">Best of {r.nPoses}</th>
            <th className="num">First under {data.threshold} Å</th>
            <th className="num">Vina</th>
            <th className="num">CNN</th>
            <th></th>
          </tr>
        </thead>
        <tbody>
          {data.results.map((x, i) => (
            <tr key={`${x.entry}${x.copy}`}
              onClick={() => { setSelected(i); setVariant('base'); setShownRanks([1]) }}
              style={{ cursor: 'pointer',
                fontWeight: i === selected ? 600 : 400,
                background: i === selected ? 'var(--accent-soft)' : undefined }}>
              <td>{x.entry} · {x.copy}</td>
              <td>{x.drug}</td>
              <td className="num">{x.region}</td>
              <td className="num">{x.inputShapeRmsd.toFixed(2)} Å</td>
              <td className="num" style={{ color: x.passed ? undefined : POSE_BAD }}>
                {x.topPoseRmsd.toFixed(2)} Å
              </td>
              <td className="num">{x.bestRmsd.toFixed(2)} Å</td>
              <td className="num">{x.firstRank ?? 'none'}</td>
              <td className="num">{x.vina?.toFixed(2)}</td>
              <td className="num">{x.cnnScore?.toFixed(3)}</td>
              <td className="num" style={{ color: x.passed ? POSE_OK : POSE_BAD }}>
                {x.passed ? 'pass' : 'fail'}
              </td>
            </tr>
          ))}
        </tbody>
      </table>

      <div className="browser" style={{ gridTemplateColumns: '1fr 320px' }}>
        <div>
          <PoseView result={shownResult} shownRanks={shownRanks}
            threshold={data.threshold} posesFile={posesFile} />
          <div className="legend">
            <span><i style={{ background: CRYSTAL }} />crystal pose (the answer)</span>
            <span><i style={{ background: POSE_OK }} />docked, within {data.threshold} Å</span>
            <span><i style={{ background: POSE_BAD }} />docked, outside it</span>
          </div>
          <p className="note">
            Both are drawn in the deposited frame. The poses were carried out
            of their region&rsquo;s rotated frame by the pipeline before
            anything was measured, so what is drawn and what the table says
            are the same thing.
          </p>
        </div>

        <div style={{ display: 'grid', gap: 14 }}>
          {r.reruns?.length > 0 && (
            <div className="card">
              <div className="k-head">Sampling</div>
              <div className="tabs" style={{ marginTop: 8 }}>
                <button className={`tab ${variant === 'base' ? 'active' : ''}`}
                  onClick={() => { setVariant('base'); setShownRanks([1]) }}>
                  exh {data.settings.exhaustiveness}
                </button>
                {r.reruns.map((x) => (
                  <button key={x.exhaustiveness}
                    className={`tab ${variant === String(x.exhaustiveness) ? 'active' : ''}`}
                    onClick={() => {
                      setVariant(String(x.exhaustiveness)); setShownRanks([1])
                    }}>
                    exh {x.exhaustiveness}
                  </button>
                ))}
              </div>
              <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                Whether more search fixes what failed. Cost rises roughly in
                proportion, so this sets the screen&rsquo;s exhaustiveness
                from evidence rather than from the default.
              </p>
            </div>
          )}

          <div className="card">
            <div className="k-head">
              All {poses.length} poses · {r.drug}
            </div>
            <table style={{ marginTop: 6 }}>
              <thead>
                <tr><th></th><th>Rank</th><th className="num">RMSD</th>
                  <th className="num">Vina</th><th className="num">CNN</th></tr>
              </thead>
              <tbody>
                {poses.map((p) => {
                  const rank = Math.round(p.rank)
                  const good = p.rmsd_A <= data.threshold
                  return (
                    <tr key={rank}>
                      <td>
                        <input type="checkbox"
                          checked={shownRanks.includes(rank)}
                          onChange={(e) => setShownRanks(
                            e.target.checked
                              ? [...shownRanks, rank]
                              : shownRanks.filter((x) => x !== rank))} />
                      </td>
                      <td>{rank}</td>
                      <td className="num"
                        style={{ color: good ? POSE_OK : POSE_BAD }}>
                        {p.rmsd_A?.toFixed(2)} Å
                      </td>
                      <td className="num">{p.vina_kcal_per_mol?.toFixed(2)}</td>
                      <td className="num">{p.cnn_score?.toFixed(3)}</td>
                    </tr>
                  )
                })}
              </tbody>
            </table>
            <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
              {r.passed ? (
                <>The scores and the RMSD agree here: the pose that scores
                best is the pose that is right.</>
              ) : (
                <><strong>Read the two numeric columns against each other.</strong>{' '}
                The RMSDs say every pose is wrong; the scores say every pose
                is good. The scoring function cannot see the difference, so on
                an unknown compound nothing would flag this.</>
              )}
            </p>
          </div>
        </div>
      </div>
    </>
  )
}
