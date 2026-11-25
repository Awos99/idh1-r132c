import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'
import Modal from '../components/Modal.jsx'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'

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

/**
 * Does more search fix it, and what would that cost?
 *
 * The base run leaves a question open whenever a copy fails: nine poses, none
 * of them right, is consistent with two different failures. Either the search
 * never visited the right pose, or it visited it and the scoring function
 * ranked it below a wrong one. The two have opposite remedies, and only a
 * rerun at a higher setting can tell them apart.
 *
 * Both halves of the answer are measured, including the cost, because "more
 * search" is only an option if the screen can afford it.
 */
function MoreSearch({ r, harder, data, screenTiming }) {
  const found = harder.firstRank != null
  const base = r.seconds
  const more = harder.seconds
  const ratio = base && more ? more / base : null
  const searchRatio = harder.exhaustiveness / data.settings.exhaustiveness
  const hours = screenTiming
    ? data.siteRegionRuns * screenTiming.meanSeconds / 3600 : null
  const hoursMore = hours && ratio ? hours * ratio : null
  const fmt = (n) => n.toLocaleString(undefined, { maximumFractionDigits: 0 })

  return (
    <div className="card">
      <div className="k-head">
        Does more search fix it? · {r.drug}
      </div>
      <table style={{ marginTop: 8 }}>
        <thead>
          <tr><th>Setting</th>
            <th className="num">Top pose</th>
            <th className="num">Best of {r.nPoses}</th>
            <th className="num">First under {data.threshold} Å</th>
            <th className="num">Seconds</th></tr>
        </thead>
        <tbody>
          <tr>
            <td>exhaustiveness {data.settings.exhaustiveness}{' '}
              <span className="muted">(the screen)</span></td>
            <td className="num">{r.topPoseRmsd.toFixed(2)} Å</td>
            <td className="num">{r.bestRmsd.toFixed(2)} Å</td>
            <td className="num">{r.firstRank ?? 'none'}</td>
            <td className="num">{base != null ? base.toFixed(0) : '—'}</td>
          </tr>
          <tr>
            <td>exhaustiveness {harder.exhaustiveness}</td>
            <td className="num">{harder.topPoseRmsd?.toFixed(2)} Å</td>
            <td className="num"
              style={{ color: found ? POSE_OK : undefined, fontWeight: 600 }}>
              {harder.bestRmsd?.toFixed(2)} Å
            </td>
            <td className="num" style={{ fontWeight: 600 }}>
              {harder.firstRank ?? 'none'}
            </td>
            <td className="num">{more != null ? more.toFixed(0) : '—'}</td>
          </tr>
        </tbody>
      </table>

      {found ? (
        <Verdict
          label="Conclusion · sampling or scoring?"
          figures={[
            { n: `${harder.bestRmsd.toFixed(2)} Å`, k: `found at exhaustiveness ${harder.exhaustiveness}` },
            { n: `rank ${harder.firstRank}`, k: 'where it was ranked' },
            ...(ratio ? [{ n: `${ratio.toFixed(1)}×`, k: `the cost, for ${searchRatio}× the search` }] : []),
          ]}>
          <p>
            <strong>With {searchRatio}× the search the correct pose is found,
              and ranked {harder.firstRank}th.</strong>{' '}
            At the screen&rsquo;s setting no pose came within{' '}
            {data.threshold} Å at all ({r.bestRmsd.toFixed(2)} Å at best); at
            exhaustiveness {harder.exhaustiveness} a pose of{' '}
            {harder.bestRmsd.toFixed(2)} Å appears. So the search can reach the
            answer. What it cannot do is <em>prefer</em> it: the top-ranked
            pose is unchanged at {harder.topPoseRmsd.toFixed(2)} Å.
          </p>
          <p>
            This is a <strong>scoring failure, not a sampling failure</strong>,
            and that distinction decides what to do about it. More search does
            not fix a scoring function that ranks four wrong poses above the
            right one, so buying more search buys a longer list with the same
            answer on top.
          </p>
        </Verdict>
      ) : (
        <Verdict label="Conclusion · sampling or scoring?">
          <p>
            <strong>More search does not find it either.</strong> At{' '}
            {searchRatio}× the sampling the best of {r.nPoses} is still{' '}
            {harder.bestRmsd?.toFixed(2)} Å, so the pose is not merely
            mis-ranked; it is not being reached.
          </p>
        </Verdict>
      )}

      {ratio && (
        <Verdict kind="limit" label="And it is not affordable"
          figures={[
            ...(hours ? [{ n: `${fmt(hours)} h`, k: `the screen at exhaustiveness ${data.settings.exhaustiveness}` }] : []),
            ...(hoursMore ? [{ n: `${fmt(hoursMore)} h`, k: `the same screen at ${harder.exhaustiveness}` }] : []),
          ]}>
          <p>
            The same run costs <strong>{ratio.toFixed(1)}× as much</strong>{' '}
            ({base.toFixed(0)} s against {more.toFixed(0)} s on one machine).
            {hoursMore && <> Carried across all{' '}
              {data.siteRegionRuns.toLocaleString()} site-region runs, the
              screen goes from about {fmt(hours)} to {fmt(hoursMore)} GPU-hours,
              roughly {fmt(hoursMore / 24)} days of continuous GPU time.</>}
          </p>
          <p>
            <strong>So the screen keeps exhaustiveness{' '}
              {data.settings.exhaustiveness} and reports the limitation
              instead of paying to half-fix it.</strong>{' '}
            {fmt(hoursMore - hours)} extra GPU-hours would move this
            compound&rsquo;s correct pose from absent to fifth, and would still
            leave the wrong pose ranked first.
          </p>
        </Verdict>
      )}
    </div>
  )
}

/**
 * Pose plausibility, and the question it is constantly mistaken for.
 *
 * PoseBusters is routinely described as a way to "remove bad poses". It is
 * not. It removes IMPOSSIBLE poses: bond lengths outside chemical bounds,
 * atoms overlapping the protein, rings bent flat the wrong way. Whether a
 * physically unobjectionable pose is the RIGHT one is a different question,
 * and nothing in these checks addresses it.
 *
 * The distinction is only visible where the answer is known, which is here,
 * and it is worth stating plainly because the screen's reflex, to filter
 * poses before ranking them, rests on it.
 */
function PoseBustersPanel({ pb, data }) {
  const invalid = pb.checked - pb.valid
  return (
    <div className="card">
      <div className="k-head">Pose plausibility · PoseBusters</div>
      <p className="note" style={{ marginTop: 8 }}>
        Checks that need no crystal structure: ligand chemistry, internal
        geometry and the ligand against the receptor, its cofactor and its
        waters. These are the only quality checks a library compound can be
        given, since RMSD needs an answer to compare against.
      </p>
      <div className="vgrid" style={{ borderTop: 0, paddingTop: 0 }}>
        <div><b>{pb.valid} / {pb.checked}</b>poses physically valid</div>
        <div><b>{pb.topRankedValid} / {pb.topRanked}</b>top-ranked poses valid</div>
        <div><b>{pb.worstRankInvalid ?? '—'}</b>best rank of any invalid pose</div>
      </div>

      <Verdict
        label="Conclusion · does this filter out wrong answers?"
        figures={[
          { n: String(invalid), k: 'poses rejected as impossible' },
          { n: String(pb.topWrongButValid), k: 'wrong top poses it accepts' },
        ]}>
        <p>
          <strong>No. It rejects impossible poses, not wrong ones.</strong>{' '}
          {invalid} of the {pb.checked} poses fail a physical check, and every
          one of them was already ranked {pb.worstRankInvalid}th or lower.
          Every pose ranked first passes, including the{' '}
          {pb.topWrongButValid} that are wrong by RMSD.
        </p>
        <p>
          So applying this as a filter before ranking would not have corrected
          a single top-ranked answer in this validation. The pose that is
          4.15 Å from ivosidenib&rsquo;s crystal position, and the ones that
          land in the wrong subunit 13.9 and 16.6 Å away, are all perfectly
          sound pieces of chemistry sitting in the wrong place.
        </p>
      </Verdict>

      <Verdict label="What it is worth doing anyway">
        <p>
          In the screen there is no crystal pose, so RMSD does not exist and
          this becomes <strong>the only quality signal available</strong>. Its
          job there is to stop a physically impossible pose being reported as
          a hit, which is a real failure mode and a cheap one to remove. It is
          a sanity check on the hit list, not a correction to the ranking, and
          the numbers above are what licenses describing it that way.
        </p>
      </Verdict>
    </div>
  )
}

/**
 * Does the neural network earn its place?
 *
 * The honest way to ask this is not "is the answer better with it", which
 * confounds searching and choosing. The two runs share a seed, so the search
 * visits the same places and returns the same nine poses; the best-of-nine
 * column below is identical in every row, which is the proof of that. The
 * only thing that differs is which of those nine is ranked first.
 *
 * So the comparison isolates one question: given an identical set of
 * candidates, does the CNN pick a better one than Vina's own score does?
 */
function ScoringCompared({ data }) {
  const rows = data.results.map((x) => {
    const off = x.reruns?.find((v) => v.tag === 'cnnnone')
    return off ? {
      key: `${x.entry}${x.copy}`, entry: x.entry, copy: x.copy, drug: x.drug,
      best: x.bestRmsd, offBest: off.bestRmsd,
      on: x.topPoseRmsd, off: off.topPoseRmsd,
    } : null
  }).filter(Boolean)
  if (!rows.length) return null

  const t = data.threshold
  const better = rows.filter((r) => r.on < r.off - 0.005)
  const worse = rows.filter((r) => r.on > r.off + 0.005)
  const rescued = rows.filter((r) => r.on <= t && r.off > t)
  const sameSearch = rows.every((r) => Math.abs(r.best - r.offBest) < 0.005)

  return (
    <div className="card">
      <div className="k-head">Does the neural network earn its place?</div>
      <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
        Both runs use the same seed, so the search is identical and returns
        the same nine poses. Only the ranking differs. That makes this a clean
        test of one thing: given the same candidates, which scorer picks the
        better one?
      </p>
      <table>
        <thead>
          <tr>
            <th>Copy</th><th>Drug</th>
            <th className="num">Best of {data.results[0]?.nPoses} available</th>
            <th className="num">Vina alone picks</th>
            <th className="num">With CNN picks</th>
            <th></th>
          </tr>
        </thead>
        <tbody>
          {rows.map((r) => {
            const onOk = r.on <= t
            const offOk = r.off <= t
            return (
              <tr key={r.key}>
                <td>{r.entry} · {r.copy}</td>
                <td>{r.drug}</td>
                <td className="num muted">{r.best?.toFixed(2)} Å</td>
                <td className="num" style={{ color: offOk ? POSE_OK : POSE_BAD }}>
                  {r.off?.toFixed(2)} Å
                </td>
                <td className="num" style={{
                  color: onOk ? POSE_OK : POSE_BAD,
                  fontWeight: r.on < r.off - 0.005 ? 600 : 400 }}>
                  {r.on?.toFixed(2)} Å
                </td>
                <td className="num" style={{ fontSize: 11.5 }}>
                  {r.on <= t && r.off > t
                    ? <span style={{ color: POSE_OK, fontWeight: 600 }}>
                        fail → pass</span>
                    : r.on < r.off - 0.005
                      ? <span style={{ color: POSE_OK }}>closer</span>
                      : <span className="muted">unchanged</span>}
                </td>
              </tr>
            )
          })}
        </tbody>
      </table>

      <Verdict label="Conclusion · the CNN is doing the discriminating"
        figures={[
          { n: `${better.length} / ${rows.length}`, k: 'copies where the CNN picks better' },
          { n: String(worse.length), k: 'copies where it picks worse' },
          { n: `${rescued.length}`, k: 'copies it moves from fail to pass' },
        ]}>
        <p>
          {sameSearch && (
            <><strong>The search finds the same poses either way.</strong>{' '}
            The best-of-{data.results[0]?.nPoses} column is identical in every
            row, so nothing here is about sampling. </>)}
          <strong>The CNN picks a better pose in {better.length} of{' '}
            {rows.length} copies and a worse one in {worse.length}.</strong>{' '}
          {rescued.length > 0 && <>On that alone, {rescued.length} copies move
            from outside the {t} Å threshold to inside it.</>}
        </p>
        <p>
          This reverses the obvious economy. The CNN is the part that needs
          the GPU, so dropping it looks like the cheap first pass a staged
          screen would use. Measured, it is the part separating a right answer
          from a wrong one, and Vina&rsquo;s own score cannot do it: the
          correct poses were already in its list and it ranked them below
          worse ones.
        </p>
      </Verdict>

      <p className="note" style={{ marginBottom: 0 }}>
        What this does <em>not</em> measure: the CNN-off runs carry no timing,
        so the saving from dropping it is not quantified here. The comparison
        above is about quality only.
      </p>
    </div>
  )
}

export default function ValidationStage({ stage, onOpen, ready, facts }) {
  const f = facts || {}
  const wp = f.wrongPose
  const [data, setData] = useState(null)
  const [selected, setSelected] = useState(0)
  const [shownRanks, setShownRanks] = useState([1])
  const [showProtein, setShowProtein] = useState(true)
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
    : r.reruns?.find((x) => x.tag === variant)
  const poses = rerun ? rerun.allPoses : r.allPoses
  const busters = (rerun ? rerun.poseBusters : r.poseBusters) || []
  const posesFile = rerun ? rerun.poses : r.files.poses
  const shownResult = { ...r, allPosesShown: poses }
  const passed = data.results.filter((x) => x.passed).length

  // Copies and molecules are different counts and the difference matters: a
  // homodimer contributes two copies of one molecule, so "4 of 5" and
  // "2 of 3" describe the same result at different grains. Both are stated
  // because quoting only the copy count overstates the molecular coverage.
  const byDrug = {}
  data.results.forEach((x) => { (byDrug[x.drug] ||= []).push(x) })
  const drugs = Object.keys(byDrug)
  const drugsOk = drugs.filter((d) => byDrug[d].every((x) => x.passed))
  const drugsBad = drugs.filter((d) => !byDrug[d].every((x) => x.passed))
  const okRmsds = data.results.filter((x) => x.passed).map((x) => x.topPoseRmsd)
  const pb = data.poseBusters

  // Where the known binders sit against ordinary library compounds. The
  // redocking table answers "is the pose right"; this answers "would the
  // ranking keep the compound", which is what the screen is for.
  const libBest = data.libraryScores?.length ? data.libraryScores[0] : null
  const libMedian = data.libraryScores?.length
    ? data.libraryScores[Math.floor(data.libraryScores.length / 2)] : null
  const worstRefVina = Math.max(
    ...data.results.filter((x) => x.vina != null).map((x) => x.vina))

  // CNN rescoring on against off, over every copy rather than the selected
  // one: a setting is judged on the whole validation set, not on whichever
  // row happens to be open.
  const cnnOffPass = data.results.filter((x) => {
    const off = x.reruns?.find((v) => v.tag === 'cnnnone')
    return off && off.topPoseRmsd != null && off.topPoseRmsd <= data.threshold
  }).length
  const anyCnnOff = data.results.some(
    (x) => x.reruns?.some((v) => v.tag === 'cnnnone'))

  // A rerun at a HIGHER exhaustiveness than the screen's, if one exists for
  // this copy. It answers a question the base run cannot: when a pose is not
  // found, is that because the search did not look hard enough, or because
  // the scoring function cannot recognise it once found?
  const harder = r.reruns?.find(
    (x) => x.exhaustiveness > data.settings.exhaustiveness)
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

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: '3', k: 'search regions, chosen in step 03' },
        { n: '5', k: 'deposited ligand copies with a known answer' },
        { n: '3', k: 'drugs they belong to' },
        { n: `${data.settings.exhaustiveness}`, k: 'exhaustiveness' },
        { n: data.settings.cnn, k: 'CNN scoring' },
      ]}>
      <p>
        Each ligand is rebuilt from its chemical template, given a fresh
        conformer, and docked back into the region it came from. The crystal
        pose is never shown to the search; it is used only afterwards, to
        measure how close the answer came.
      </p>
      </Inputs>

      <Band hint="the measurement, then what it bounds">Analysis</Band>
      <>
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

      <Verdict figures={[
        { n: `${passed} / ${data.results.length}`, k: 'ligand copies recovered' },
        { n: `${drugsOk.length} / ${drugs.length}`, k: 'molecules recovered' },
        { n: `${Math.min(...okRmsds).toFixed(2)}–${Math.max(...okRmsds).toFixed(2)} Å`,
          k: 'range over the recovered copies' },
      ]}>
        <p>
          <strong>The method reproduces the deposited pose for{' '}
            {drugsOk.length} of the {drugs.length} molecules, in {passed} of
            the {data.results.length} copies.</strong>{' '}
          {drugsOk.join(' and ')} are recovered at rank 1 in both subunits,
          to within {Math.max(...okRmsds).toFixed(2)} Å. {drugsBad.join(' and ')}{' '}
          {drugsBad.length === 1 ? 'is' : 'are'} not.
        </p>
        <p>
          This is the measurement the screen rests on: it says what the
          method recovers when the answer is already known, and so bounds
          what may be believed when it is not.
        </p>
      </Verdict>

      {drugsBad.length > 0 && (
        <Verdict kind="limit" figures={[
          { n: `${byDrug[drugsBad[0]][0].topPoseRmsd.toFixed(2)} Å`,
            k: 'top pose, against the crystal' },
          { n: `${byDrug[drugsBad[0]][0].bestRmsd.toFixed(2)} Å`,
            k: `best of ${byDrug[drugsBad[0]][0].nPoses}` },
        ]}>
          <p>
            <strong>{drugsBad.join(' and ')} is not reproduced at the
              screen&rsquo;s settings</strong>, and it is the largest and most
            flexible of the three. The screen may therefore place a large,
            flexible compound in the right pocket with the wrong orientation,
            and nothing in the score would say so.
          </p>
          {wp && (
            <p>
              What the failure is <em>not</em>: the pose is not in the wrong
              place. Its centroid is {wp.centroidOffset} Å from the crystal
              pose and it shares {wp.sharedContacts} of the{' '}
              {wp.crystalContacts} residues the deposited ligand contacts,
              including {wp.anchors.join(' and ')}, which is what the pose
              rule uses to call a pose allosteric. The compound would be found
              and classified correctly; its orientation would be wrong.
            </p>
          )}
        </Verdict>
      )}

      {libBest != null && (
        <Verdict label="Conclusion · the ranking would still retain it"
          figures={[
            { n: `${worstRefVina.toFixed(2)}`, k: 'weakest of the three known binders' },
            { n: `${libBest.toFixed(2)}`, k: 'best of the 20 library compounds' },
            { n: `${libMedian.toFixed(2)}`, k: 'library median, kcal/mol' },
          ]}>
          <p>
            <strong>All five known-binder poses score better than every one
              of the {data.libraryScores.length} library compounds
              tested.</strong> Ivosidenib&rsquo;s {worstRefVina.toFixed(2)}{' '}
            kcal/mol is the weakest of the three drugs and still beats the
            library&rsquo;s best at {libBest.toFixed(2)}, against a median of{' '}
            {libMedian.toFixed(2)}. A score-ranked screen would retain all
            three.
          </p>
          <p>
            Two things this does <em>not</em> say. A Vina score is not a
            measured affinity, and the CNN score is a confidence that the pose
            is a plausible binding pose, not a strength of binding; the
            affinity-like output is CNNaffinity. And in
            ivosidenib&rsquo;s case <strong>the score was earned by the wrong
              pose</strong>. The screen reaches the right verdict about the
            compound through a pose that is 4.15 Å out, which is detectable
            here only because the answer is known.
          </p>
          <p className="muted" style={{ fontSize: 12, marginTop: 7 }}>
            The 20 were docked into 6IO0 region A, so the comparison is exact
            for the 6IO0 ligands and indicative across regions.
          </p>
        </Verdict>
      )}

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
                What each setting buys, measured rather than assumed, because
                these set the screen&rsquo;s budget. Each tab redraws the
                viewer and the pose table below with that run&rsquo;s poses.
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
                  <th className="num">Vina</th><th className="num">CNN</th>
                  {busters.some(Boolean) && <th className="num">Physical</th>}</tr>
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
                      {busters.some(Boolean) && (
                        <td className="num" title={
                          busters[rank - 1]?.failed?.join(', ') || ''}>
                          {busters[rank - 1] == null ? '—'
                            : busters[rank - 1].valid
                              ? <span style={{ color: POSE_OK }}>ok</span>
                              : <span style={{ color: POSE_BAD }}>fails</span>}
                        </td>
                      )}
                    </tr>
                  )
                })}
              </tbody>
            </table>
            <Verdict kind={r.passed ? undefined : 'limit'}
              label={r.passed
                ? 'Conclusion · score and truth agree here'
                : 'Conclusion · the score cannot see the error'}>
              {r.passed ? (
                <p>
                  <strong>The pose that scores best is the pose that is
                    right.</strong> That is what the screen needs to be true,
                  and on this copy it is.
                </p>
              ) : (
                <p>
                  <strong>Read the two numeric columns against each
                    other.</strong> The RMSDs say every pose is wrong; the
                  scores say every pose is good. The scoring function cannot
                  see the difference, so on an unknown compound, where the
                  RMSD column does not exist,{' '}
                  <strong>nothing would flag this</strong>.
                </p>
              )}
            </Verdict>
          </div>

        </div>
      </div>

      {/* Full width, below the viewer. Both of these are arguments rather
          than labels on the picture, and a 320px column turns their tables
          into two words per line. */}
      <div style={{ display: 'grid', gap: 14, marginTop: 14 }}>
        {anyCnnOff && <ScoringCompared data={data} />}
        {harder && <MoreSearch r={r} harder={harder} data={data}
          screenTiming={screenTiming} />}
        {pb && <PoseBustersPanel pb={pb} data={data} />}
      </div>

      <StepConclusion
        headline={`The method recovers the known answer for ${drugsOk.length} of the ${drugs.length} drugs, and is trusted only that far.`}
        figures={[
          { n: `${passed} / ${data.results.length}`, k: 'ligand copies recovered' },
          { n: `${drugsOk.length} / ${drugs.length}`, k: 'molecules recovered' },
          { n: `${Math.min(...okRmsds).toFixed(2)}–${Math.max(...okRmsds).toFixed(2)} Å`,
            k: 'accuracy where it works' },
        ]}
        next={{ step: '05', slug: 'screening', title: 'Screening',
                ready: ready?.has('screening') }}
        onOpen={onOpen}>
        <p>
          Both copies of {drugsOk.join(' and ')} come back at rank 1. {drugsBad.join(' and ')}{' '}
          {drugsBad.length === 1 ? 'does' : 'do'} not: the pocket is right, the
          orientation is wrong, and the score cannot tell.
        </p>
        <p>
          <strong>What the screen may claim, therefore:</strong> that a
          compound is worth looking at, not where exactly it sits. Ranking is
          sound, poses of large flexible compounds are not.
        </p>
      </StepConclusion>
      </>
    </>
  )
}
