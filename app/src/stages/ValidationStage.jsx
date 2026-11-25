import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'
import Modal from '../components/Modal.jsx'
import RegionEvidence from './RegionEvidence.jsx'

const CRYSTAL = '#1F4E79'   // the deposited answer
const POSE_OK = '#2A9D8F'   // a pose within the threshold
const POSE_BAD = '#C62828'  // a pose outside it


/**
 * Residues of a PDB with any atom within `cut` of any ligand atom.
 *
 * Computed here rather than with 3Dmol's `within` selector, which did not
 * match across models in this viewer: the result was either a wireframe of
 * every atom in the dimer, because 3Dmol draws unstyled atoms as lines, or
 * nothing at all once the model was blanked. Doing the arithmetic directly
 * is a dozen lines and is verifiable.
 *
 * Only the pocket is then drawn, which also fixes the framing: the whole
 * dimer fills the view and buries the ligand, answering the opposite of the
 * question being asked, which is whether the pose sits IN the site.
 */
function pocketResidues(pdbText, ligandXyz, cut = 6.0) {
  const byChain = {}
  const cut2 = cut * cut
  for (const line of pdbText.split('\n')) {
    if (!line.startsWith('ATOM') && !line.startsWith('HETATM')) continue
    const resn = line.slice(17, 20).trim()
    if (resn === 'HOH') continue          // discarded before docking
    const x = parseFloat(line.slice(30, 38))
    const y = parseFloat(line.slice(38, 46))
    const z = parseFloat(line.slice(46, 54))
    for (const [lx, ly, lz] of ligandXyz) {
      const dx = x - lx, dy = y - ly, dz = z - lz
      if (dx * dx + dy * dy + dz * dz <= cut2) {
        const chain = line.slice(21, 22)
        const resi = parseInt(line.slice(22, 26), 10)
        ;(byChain[chain] = byChain[chain] || new Set()).add(resi)
        break
      }
    }
  }
  return Object.fromEntries(
    Object.entries(byChain).map(([c, set]) => [c, [...set]]))
}

/** Atom coordinates from an SDF V2000 block. */
function sdfCoords(sdf) {
  const lines = sdf.split('\n')
  const n = parseInt(lines[3]?.slice(0, 3), 10)
  if (!Number.isFinite(n)) return []
  return lines.slice(4, 4 + n).map((l) => [
    parseFloat(l.slice(0, 10)), parseFloat(l.slice(10, 20)),
    parseFloat(l.slice(20, 30)),
  ]).filter((c) => c.every(Number.isFinite))
}

/**
 * Crystal pose and docked poses, overlaid in the deposited frame.
 *
 * Both are already in that frame: the poses were carried out of their
 * region's rotated frame by the pipeline before anything was measured. The
 * viewer draws what was measured, so what you see and what the RMSD column
 * says are the same thing.
 */
function PoseView({ result, shownRanks, threshold, posesFile, showProtein }) {
  const host = useRef(null)
  const viewer = useRef(null)
  const [state, setState] = useState('loading')

  useEffect(() => {
    if (!host.current || !result) return
    if (!result.files?.crystal) { setState('missing'); return }
    if (!viewer.current) {
      viewer.current = $3Dmol.createViewer(host.current, {
        backgroundColor: 'white', antialias: true,
      })
    }
    const v = viewer.current
    let cancelled = false
    setState('loading')

    const entry = result.entry.toLowerCase()
    Promise.all([
      fetch(`/data/validation/${result.files.crystal}`).then((r) => r.text()),
      posesFile ? fetch(`/data/validation/${posesFile}`).then((r) => r.text()) : null,
      showProtein
        ? fetch(`/data/receptors/structures/${entry}.pdb`)
          .then((r) => (r.ok ? r.text() : null)).catch(() => null)
        : null,
    ])
      .then(([crystalSdf, posesSdf, proteinPdb]) => {
        if (cancelled) return
        v.clear()

        // Style each model through the handle addModel returns, never through
        // a {model: n} selector. An earlier version used {model: -1} meaning
        // "the one just added"; 3Dmol does not read it that way, so every
        // pose silently took the last style applied and the colour that
        // encodes pass or fail was wrong.
        // Models are styled through explicit indices. An earlier version
        // used {model: -1} for "the one just added", which 3Dmol does not
        // read that way, so every pose took the last style applied and the
        // colour encoding pass or fail was wrong.
        let idx = 0
        v.addModel(crystalSdf, 'sdf')
        const crystalIdx = idx++
        v.setStyle({ model: crystalIdx },
          { stick: { radius: 0.22, color: CRYSTAL } })

        if (proteinPdb) {
          v.addModel(proteinPdb, 'pdb')
          const protIdx = idx++
          // Blank first: 3Dmol draws any atom with no style as a line, so an
          // unstyled dimer appears as a wireframe over everything.
          v.setStyle({ model: protIdx }, {})
          const near = pocketResidues(proteinPdb, sdfCoords(crystalSdf), 6.0)
          const colour = { A: '#7E8CA0', B: '#C9A978' }
          for (const [chain, resi] of Object.entries(near)) {
            if (!resi.length) continue
            v.addStyle({ model: protIdx, chain, resi },
              { cartoon: { color: colour[chain] || '#9A9A93', opacity: 0.5 },
                stick: { radius: 0.1, colorscheme: 'grayCarbon' } })
          }
        }

        if (posesSdf) {
          // One model per pose, so each can be shown or hidden on its own.
          //
          // Split on the terminator INCLUDING its newline. Splitting on
          // '$$$$' alone leaves the previous record's trailing newline at the
          // head of the next block, which shifts the molfile's four-line
          // header by one: the first pose parses and every later one does
          // not. The symptom is a checkbox that ticks and changes nothing,
          // with no error anywhere, because 3Dmol accepts the block and finds
          // no atoms in it.
          const blocks = posesSdf
            .split(/\$\$\$\$\r?\n/)
            .map((b) => b.replace(/^\r?\n(?=\r?\n)/, ''))
            .filter((b) => b.trim())
          blocks.forEach((b, i) => {
            const rank = i + 1
            if (!shownRanks.includes(rank)) return
            const rec = result.allPosesShown?.[i]
            const good = rec && rec.rmsd_A <= threshold
            v.addModel(b + '$$$$\n', 'sdf')
            v.setStyle({ model: idx++ }, {
              stick: { radius: 0.14, color: good ? POSE_OK : POSE_BAD },
            })
          })
        }

        v.zoomTo({ model: crystalIdx })
        v.zoom(0.55)
        v.render()
        setState('ready')
      })
      .catch(() => setState('error'))

    return () => { cancelled = true }
  }, [result?.copy, posesFile, shownRanks.join(','), threshold, showProtein])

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
      {state === 'missing' && (
        <div className="viewer-empty">
          Pose files not present for this copy.
        </div>
      )}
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
  const [showProtein, setShowProtein] = useState(true)
  const [variant, setVariant] = useState('base')
  const [open, setOpen] = useState(false)
  const [tab, setTab] = useState('redock')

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
    : r.reruns?.find((x) => x.tag === variant)
  const poses = rerun ? rerun.allPoses : r.allPoses
  const posesFile = rerun ? rerun.poses : r.files.poses
  const shownResult = { ...r, allPosesShown: poses }
  const passed = data.results.filter((x) => x.passed).length
  // Cost is reported PER EXHAUSTIVENESS. Averaging a rerun at a higher
  // setting together with the screen's own setting states a rate that was
  // never measured at either.
  const byExh = data.timingsByExhaustiveness || {}
  const screenExh = String(data.settings.exhaustiveness)
  const screenTiming = byExh[screenExh]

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
        {screenTiming ? (
          <div className="card stat">
            <div className="n">{screenTiming.meanSeconds.toFixed(0)} s</div>
            <div className="k">
              mean per run at exhaustiveness {screenExh} ·{' '}
              {(data.siteRegionRuns * screenTiming.meanSeconds / 3600)
                .toLocaleString(undefined, { maximumFractionDigits: 0 })}{' '}
              GPU-hours for the full screen
            </div>
          </div>
        ) : (
          <div className="card stat">
            <div className="n">
              {Object.entries(byExh).map(([k, v]) =>
                `${v.meanSeconds.toFixed(0)} s`).join(' / ') || '—'}
            </div>
            <div className="k">
              measured at exhaustiveness {Object.keys(byExh).join(', ') || '—'}{' '}
              only. The screen&rsquo;s own setting ({screenExh}) has no
              timing in this run&rsquo;s log.
            </div>
          </div>
        )}
      </div>

      {open && <WhatThisMeans data={data} onClose={() => setOpen(false)} />}

      <div className="tabs" style={{ marginBottom: 16 }}>
        <button className={`tab ${tab === 'redock' ? 'active' : ''}`}
          onClick={() => setTab('redock')}>Redocking</button>
        <button className={`tab ${tab === 'regions' ? 'active' : ''}`}
          onClick={() => setTab('regions')}>Region design</button>
      </div>

      {tab === 'regions' && <RegionEvidence />}

      {tab === 'redock' && (<>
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
            threshold={data.threshold} posesFile={posesFile}
            showProtein={showProtein} />
          <div className="legend">
            <span><i style={{ background: CRYSTAL }} />crystal pose (the answer)</span>
            <span><i style={{ background: POSE_OK }} />docked, within {data.threshold} Å</span>
            <span><i style={{ background: POSE_BAD }} />docked, outside it</span>
          </div>
          <div className="toggles">
            <label>
              <input type="checkbox" checked={showProtein}
                onChange={(e) => setShowProtein(e.target.checked)} />
              show the receptor and the residues lining the site
            </label>
            {poses.length > 1 && (
              <label>
                <input type="checkbox"
                  checked={shownRanks.length === poses.length}
                  onChange={(e) => setShownRanks(
                    e.target.checked
                      ? poses.map((p) => Math.round(p.rank))
                      : [1])} />
                show all {poses.length} poses at once
              </label>
            )}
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
              <div className="k-head">Settings compared</div>
              <div className="tabs" style={{ marginTop: 8 }}>
                <button className={`tab ${variant === 'base' ? 'active' : ''}`}
                  onClick={() => { setVariant('base'); setShownRanks([1]) }}>
                  exh {data.settings.exhaustiveness} · cnn {data.settings.cnn}
                </button>
                {r.reruns.map((x) => (
                  <button key={x.tag}
                    className={`tab ${variant === x.tag ? 'active' : ''}`}
                    onClick={() => { setVariant(x.tag); setShownRanks([1]) }}>
                    {x.label}
                  </button>
                ))}
              </div>
              <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                What each setting buys. More search costs roughly in
                proportion; turning CNN rescoring off is the cheap first pass
                a staged screen would use. Both are measured here rather than
                assumed, because they set the screen&rsquo;s budget.
              </p>
            </div>
          )}

          <div className="card">
            <div className="k-head">
              {poses.length > 0
                ? `All ${poses.length} poses · ${r.drug}`
                : `${r.drug} · poses not available`}
            </div>
            {poses.length === 0 && (
              <p className="note" style={{ marginTop: 8 }}>
                The measurements for this copy are in{' '}
                <code>results/tables/validation_redock.csv</code> and in the
                table above; the pose files themselves are not in{' '}
                <code>data/interim/docking/validation/</code>. They are not
                tracked by git, so a folder replaced rather than merged loses
                them. Re-running{' '}
                <code>03_redock.py</code> after restoring the{' '}
                <code>*_poses.sdf</code> files rebuilds everything derived
                from them.
              </p>
            )}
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
      </>)}
    </>
  )
}
