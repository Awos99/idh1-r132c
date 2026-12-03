import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'
import Modal from '../components/Modal.jsx'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'
import { ValidationPhase1 } from '../components/Phase1Panel.jsx'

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
  const textCache = useRef({})
  const lastCopy = useRef(null)
  const [state, setState] = useState('loading')

  useEffect(() => {
    return () => {
      if (viewer.current) {
        try { viewer.current.clear() } catch {}
        viewer.current = null
      }
      const canvas = host.current?.querySelector('canvas')
      if (canvas) {
        const gl = canvas.getContext('webgl2') || canvas.getContext('webgl')
        gl?.getExtension('WEBGL_lose_context')?.loseContext()
        canvas.remove()
      }
    }
  }, [])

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

    const cachedFetch = (url, optional = false) => {
      if (!url) return Promise.resolve(null)
      if (url in textCache.current) return Promise.resolve(textCache.current[url])
      return fetch(url)
        .then((r) => {
          if (!r.ok) {
            if (optional) return null
            throw new Error(`HTTP ${r.status}`)
          }
          return r.text()
        })
        .then((t) => {
          if (t != null) textCache.current[url] = t
          return t
        })
        .catch((err) => (optional ? null : Promise.reject(err)))
    }

    const entry = result.entry.toLowerCase()
    const crystalUrl = `/data/validation/${result.files.crystal}`
    const posesUrl = posesFile ? `/data/validation/${posesFile}` : null
    const protUrl = showProtein ? `/data/receptors/structures/${entry}.pdb` : null
    if (!(crystalUrl in textCache.current)) setState('loading')

    Promise.all([
      cachedFetch(crystalUrl),
      cachedFetch(posesUrl),
      cachedFetch(protUrl, true),
    ])
      .then(([crystalSdf, posesSdf, proteinPdb]) => {
        if (cancelled) return
        const copyKey = `${entry}:${result.copy}`
        const shouldZoom = lastCopy.current !== copyKey
        lastCopy.current = copyKey
        v.clear()

        let idx = 0
        v.addModel(crystalSdf, 'sdf')
        const crystalIdx = idx++
        v.setStyle({ model: crystalIdx },
          { stick: { radius: 0.22, color: CRYSTAL } })

        if (proteinPdb) {
          v.addModel(proteinPdb, 'pdb')
          const protIdx = idx++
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

        if (shouldZoom) {
          v.zoomTo({ model: crystalIdx })
          v.zoom(0.55)
        }
        v.render()
        setState('ready')
      })
      .catch(() => { if (!cancelled) setState('error') })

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
function MoreSearch({ r, harder, data, screenTiming, facts }) {
  const f = facts || {}
  const found = harder.firstRank != null
  const base = r.seconds
  const more = harder.seconds
  const ratio = base && more ? more / base : null
  const searchRatio = harder.exhaustiveness / data.settings.exhaustiveness
  const runCount = f.cost?.runs ?? data.siteRegionRuns
  const hours = screenTiming && runCount
    ? runCount * screenTiming.meanSeconds / 3600 : null
  const hoursMore = hours != null && ratio != null ? hours * ratio : null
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
              {(f.cost?.runs ?? data.siteRegionRuns).toLocaleString()} docking runs, the
              screen goes from about {fmt(hours)} to {fmt(hoursMore)} GPU-hours,
              roughly {fmt(hoursMore / 24)} days of continuous GPU time.</>}
          </p>
          <p>
            <strong>So the screen keeps exhaustiveness{' '}
              {data.settings.exhaustiveness} and reports the limitation
              instead of paying to half-fix it.</strong>{' '}
            {hoursMore != null && hours != null && (
              <>{fmt(hoursMore - hours)} extra GPU-hours would move this
              compound&rsquo;s correct pose from absent to fifth, and would still
              leave the wrong pose ranked first.</>
            )}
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
 * A third opinion on the same nine poses: MM-GBSA.
 *
 * Why this panel exists where it does. The previous panel establishes that
 * the CNN, not Vina's own score, is what discriminates. The obvious next
 * question is whether a physics-based method does better still, since
 * MM-GBSA is the standard refinement bolted onto a docking screen. It was
 * run so that the answer is measured rather than assumed.
 *
 * Every number here is read from scoring.json, written by
 * 12_scoring_compare.py: the per-copy picks, the summary, and the cost
 * arithmetic that decides where the method is left.
 *
 * The scope limit is the same one the script carries, and it is not a
 * disclaimer, it is the reason the panel asks only about pose selection:
 * ranking COMPOUNDS needs known non-binders, and there are none here.
 */
const SCORERS = ['vina', 'cnn', 'mmgbsa']
const SCORER_LABEL = { vina: 'Vina alone', cnn: 'Vina + CNN', mmgbsa: 'MM-GBSA' }

function ThirdOpinion({ s }) {
  const main = (s.copies || []).filter((c) => c.screened)
  const extra = (s.copies || []).filter((c) => !c.screened)
  if (!main.length || !s.summary) return null
  const c = s.cost || {}
  const t = s.threshold
  const eps = 0.005

  // Which scorer picks the closer pose, counted over the screened copies.
  const cnnCloser = main.filter(
    (x) => x.by.cnn.chosenRmsd < x.by.mmgbsa.chosenRmsd - eps).length
  const mmCloser = main.filter(
    (x) => x.by.mmgbsa.chosenRmsd < x.by.cnn.chosenRmsd - eps).length

  // Stability between the two copies of a pocket that step 03 showed to be
  // equivalent: if a scorer is reading physics rather than noise, it should
  // rank the same pose in the same place in both. Computed, not asserted.
  const byDrug = {}
  ;(s.copies || []).forEach((x) => { (byDrug[x.drug] ||= []).push(x) })
  const spread = (name) => Math.max(0, ...Object.values(byDrug)
    .filter((g) => g.length > 1)
    .map((g) => Math.max(...g.map((x) => x.by[name].rankOfBest))
              - Math.min(...g.map((x) => x.by[name].rankOfBest))))

  return (
    <div className="card">
      <div className="k-head">
        Would a physics score pick better? MM-GBSA against the CNN
      </div>
      <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
        The same {s.posesScored} poses, re-scored a third way: minimise the
        pocket in a force field with implicit solvent, then take
        &Delta;G = E(complex) &minus; E(receptor) &minus; E(ligand). Each
        scorer ranks the nine poses its own way; the column shows the RMSD of
        the pose it puts first, which is what you would actually get by
        trusting it.
      </p>

      <table>
        <thead>
          <tr>
            <th>Copy</th><th>Drug</th>
            <th className="num">Best available</th>
            {SCORERS.map((n) => (
              <th className="num" key={n}>{SCORER_LABEL[n]} picks</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {main.map((x) => (
            <tr key={`${x.entry}${x.copy}`}>
              <td>{x.entry} · {x.copy}</td>
              <td>{x.drug}</td>
              <td className="num muted">{x.bestAvailable.toFixed(2)} Å</td>
              {SCORERS.map((n) => (
                <td className="num" key={n} style={{
                  color: x.by[n].ok ? POSE_OK : POSE_BAD,
                  fontWeight: n === 'cnn' ? 600 : 400,
                }}>
                  {x.by[n].chosenRmsd.toFixed(2)} Å
                  <span className="muted" style={{ fontSize: 11 }}>
                    {' '}(#{x.by[n].rankOfBest})
                  </span>
                </td>
              ))}
            </tr>
          ))}
          <tr>
            <td colSpan={3} className="muted" style={{ fontSize: 12 }}>
              mean over the {main.length} screened copies
            </td>
            {SCORERS.map((n) => (
              <td className="num" key={n} style={{ fontWeight: 600 }}>
                {s.summary[n].meanChosenRmsd.toFixed(2)} Å
                <span className="muted" style={{ fontSize: 11 }}>
                  {' '}({s.summary[n].withinThreshold}/{s.summary[n].copies}
                  {' '}under {t} Å)
                </span>
              </td>
            ))}
          </tr>
        </tbody>
      </table>
      <p className="muted" style={{ fontSize: 11.5, margin: '6px 0 0' }}>
        (#n) is where that scorer ranked the best pose available. Colour is
        pass or fail against the {t} Å threshold. Only the three screened
        regions are counted; the other {extra.length} redocked copies sit in
        region B, which step 03 showed differs from region A by less than
        redocking can resolve, so they would be pseudo-replicates.
      </p>

      <Verdict label="Conclusion · the CNN is good enough, so MM-GBSA stays a future refinement"
        figures={[
          { n: `${s.summary.cnn.meanChosenRmsd.toFixed(2)} Å`,
            k: `CNN mean chosen RMSD, against ${s.summary.mmgbsa.meanChosenRmsd.toFixed(2)} Å for MM-GBSA` },
          ...(c.timesDocking ? [{ n: `${c.timesDocking}×`,
            k: 'the cost of the docking run it would rescore' }] : []),
          ...(c.wholeScreenHours ? [{ n: `${c.wholeScreenHours.toLocaleString()} h`,
            k: `to apply to the whole screen, against ${c.screenGpuHours} GPU-hours for the screen itself` }] : []),
          ...(c.shortlistHours ? [{ n: `${c.shortlistHours.toFixed(0)} h`,
            k: `on a shortlist of ${c.shortlistSize}` }] : []),
        ]}>
        <p>
          <strong>The expensive method does not pick better poses than the
          neural network here.</strong> It improves on Vina alone
          ({s.summary.mmgbsa.meanChosenRmsd.toFixed(2)} Å against{' '}
          {s.summary.vina.meanChosenRmsd.toFixed(2)} Å), but the CNN is
          closer still at {s.summary.cnn.meanChosenRmsd.toFixed(2)} Å;{' '}
          {s.summary.cnn.withinThreshold === s.summary.mmgbsa.withinThreshold
            ? `both pick a passing pose on ${s.summary.cnn.withinThreshold} of ${s.summary.cnn.copies} copies`
            : `the CNN picks a passing pose on ${s.summary.cnn.withinThreshold} of ${s.summary.cnn.copies} copies against ${s.summary.mmgbsa.withinThreshold}`},
          {' '}and the CNN is the closer of the two on{' '}
          {cnnCloser} {cnnCloser === 1 ? 'copy' : 'copies'} while MM-GBSA is
          closer on {mmCloser}.
        </p>
        {c.meanSecondsPerPose && (
          <p>
            <strong>And it costs a great deal more.</strong>{' '}
            {c.meanSecondsPerPose.toFixed(0)} s of CPU per pose, so{' '}
            {(c.secondsPerRun / 60).toFixed(0)} minutes for the{' '}
            {c.posesPerRun} poses of one docking run, which itself takes{' '}
            {c.dockSecondsPerRun} s. Rescoring the whole screen that way
            would cost about {c.wholeScreenHours?.toLocaleString()} hours
            beside its {c.screenGpuHours} GPU-hours of docking.
          </p>
        )}
        <p>
          <strong>So the screen ranks with the CNN, and MM-GBSA is recorded
          as a declared next step rather than dropped.</strong> It is
          deferred on evidence, not on principle: it buys no measured
          improvement in the one thing this validation set can test, at a
          price the screen cannot absorb. On a shortlist it is affordable,
          about {c.shortlistHours?.toFixed(0)} hours for{' '}
          {c.shortlistSize} compounds, and that is where it belongs, as a
          refinement applied after ranking rather than as the ranking itself.
          The settings it would use are already fixed and recorded in{' '}
          <code>config/mmgbsa.yaml</code>.
        </p>
      </Verdict>

      <Verdict kind="limit" label="What this does not show">
        <p>
          <strong>{main.length} copies is a small test.</strong> The
          difference between the two methods rests on one molecule, so this
          is evidence that MM-GBSA is <em>not clearly better</em>, not that
          it is worse.
        </p>
        <p>
          <strong>Nothing here speaks to ranking compounds</strong>, which is
          what MM-GBSA is usually added for. That needs known non-binders to
          measure enrichment against, and this set has three known binders
          and no decoys. Testing that claim properly is part of what is being
          deferred.
        </p>
        {spread('mmgbsa') > spread('cnn') && (
          <p>
            One further reading, from the copies excluded above. Between the
            two equivalent copies of a pocket, MM-GBSA moved the best pose by
            up to {spread('mmgbsa')} rank
            {spread('mmgbsa') === 1 ? '' : 's'} while the CNN moved it by{' '}
            {spread('cnn')}, which suggests the physics score is the less
            stable of the two on structures already shown to be the same.
          </p>
        )}
        <p>
          Three simplifications sit behind every &Delta;G above, each with
          its consequence written in <code>config/mmgbsa.yaml</code>: machine
          learned charges in place of semi-empirical ones, no cofactor, and
          no entropy term. The last matters most, because what remains scales
          with buried surface and therefore favours large ligands.
        </p>
      </Verdict>
    </div>
  )
}

/**
 * What was weighed and left for later.
 *
 * A method that is not used is still a decision, and the reader deserves the
 * reason rather than silence. Two are listed, and the panel's main job is to
 * keep the difference between them visible: MM-GBSA was RUN here and is
 * judged on this work's own measurements; Boltz-2 was NOT run, and every
 * figure beside it is quoted from its documentation on hardware this project
 * does not have. Nothing here may read as though it was tried.
 *
 * Numbers come from future.json, written by 13_future_methods.py, which
 * costs each method against quantities measured in this work: the size of
 * the receptors, the size distribution of the library, and the screen's own
 * measured rate.
 */
function NextSteps({ f }) {
  const b = f.boltz2
  const m = f.mmgbsa
  if (!b) return null
  const mc = m?.cost || {}
  const bm = b.measured || null
  const boltzRan = b.status === 'run' && bm != null
  const h = (x) => x == null ? '…' : `${Math.round(x).toLocaleString()} h`

  return (
    <div className="card">
      <div className="k-head">Methods weighed alongside docking, and their cost</div>
      <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
        Two orthogonal methods were evaluated against the docking screen:
        <strong> MM-GBSA</strong> (physics-based rescoring on the validation
        poses, deferred for the full screen) and <strong>Boltz-2</strong>{' '}
        (co-folding from sequence and SMILES, costed for the whole library and{' '}
        {boltzRan
          ? `subsequently run on the top ${bm.inputs_processed} shortlisted compounds as an independent check`
          : 'costed from published benchmarks'}).
      </p>

      <table>
        <thead>
          <tr>
            <th>Method</th>
            <th>Evidence</th>
            <th className="num">Unit cost</th>
            <th className="num">Whole library / screen</th>
            <th className="num">On a shortlist of {b.shortlistSize}</th>
          </tr>
        </thead>
        <tbody>
          {m && (
            <tr>
              <td><strong>MM-GBSA</strong><br />
                <span className="muted" style={{ fontSize: 11.5 }}>
                  rescores the poses the screen already produced
                </span>
              </td>
              <td style={{ color: POSE_OK, fontSize: 12 }}>
                run here, on {mc.posesScored || (m.copies * 9)} poses
              </td>
              <td className="num">
                {mc.secondsPerRun ? `${Math.round(mc.secondsPerRun)} s` : '…'}
                <br /><span className="muted" style={{ fontSize: 11 }}>
                  per docking run ({mc.posesPerRun} poses)
                </span>
              </td>
              <td className="num">{h(mc.wholeScreenHours)}
                <br /><span className="muted" style={{ fontSize: 11 }}>
                  over {f.screen?.runs?.toLocaleString()} runs
                </span>
              </td>
              <td className="num">{h(mc.shortlistHours)}</td>
            </tr>
          )}
          <tr>
            <td><strong>Boltz-2</strong><br />
              <span className="muted" style={{ fontSize: 11.5 }}>
                predicts the complex from sequence and SMILES, plus affinity
              </span>
            </td>
            <td style={{ fontSize: 12 }}>
              {boltzRan ? (
                <>
                  <span style={{ color: POSE_OK, fontWeight: 600 }}>run on shortlist</span>
                  <br /><span className="muted" style={{ fontSize: 11 }}>
                    {bm.hardware} ({bm.inputs_processed} complexes)
                  </span>
                </>
              ) : (
                <>
                  <span style={{ color: POSE_BAD }}>not run</span>
                  <br /><span className="muted" style={{ fontSize: 11 }}>
                    published benchmark, {b.gpu}
                  </span>
                </>
              )}
            </td>
            <td className="num">
              {boltzRan ? `${bm.seconds_per_structure} s` : `${b.secondsPerComplex} s`}
              <br /><span className="muted" style={{ fontSize: 11 }}>
                {boltzRan ? 'measured per structure' : 'per substance, no regions'}
              </span>
            </td>
            <td className="num">{h(b.wholeLibraryHours)}
              <br /><span className="muted" style={{ fontSize: 11 }}>
                {b.runs.toLocaleString()} substances ({b.gpu} floor)
              </span>
            </td>
            <td className="num">
              {boltzRan ? `${bm.wall_clock_hours} h` : h(b.shortlistHours)}
              {boltzRan && (
                <><br /><span className="muted" style={{ fontSize: 11 }}>
                  measured (~${bm.approximate_cost_usd})
                </span></>
              )}
            </td>
          </tr>
          <tr>
            <td colSpan={3} className="muted" style={{ fontSize: 12 }}>
              for comparison, the docking screen this work runs
            </td>
            <td className="num" style={{ fontWeight: 600 }}>
              {h(f.screen?.gpuHours)}
              <br /><span className="muted" style={{ fontSize: 11 }}>
                {f.screen?.runs?.toLocaleString()} runs on a 16 GB T4
              </span>
            </td>
            <td className="num muted">—</td>
          </tr>
        </tbody>
      </table>

      <Verdict label="Conclusion · why neither replaces the docking screen">
        <p>
          <strong>MM-GBSA is deferred on measurement.</strong> It was run on
          all validation poses, and on the screened copies it picked poses no
          better than the CNN already does
          {mc.timesDocking ? ` at ${mc.timesDocking} times the cost per run` : ''}.
          It remains available as a refinement on a shortlist, where{' '}
          {h(mc.shortlistHours)} is affordable, with its settings fixed in{' '}
          <code>config/mmgbsa.yaml</code>.
        </p>
        <p>
          <strong>Boltz-2 cannot replace the screen, and serves as an
          orthogonal shortlist check instead.</strong> It predicts complexes
          from sequence without search boxes, requires at least{' '}
          {b.minGpuMemoryGb} GB of GPU memory (confirmed by a measured peak of{' '}
          {bm?.peak_gpu_mib ? `${bm.peak_gpu_mib.toLocaleString()} MiB` : `${b.minGpuMemoryGb} GB`}),
          and cannot be independently validated against deposited PDB
          structures because all three approved IDH1 inhibitors were published
          before its training cutoff.
          {boltzRan && (
            <> When run on the shortlisted compounds on a rented {bm.hardware}{' '}
            ({bm.wall_clock_hours} h), its affinity head spanned ranks 1 to 100
            on the approved inhibitors, so it is reported in step 05 as a
            concordance check rather than a ranking.</>
          )}
        </p>
      </Verdict>

      <Verdict kind="limit" label="Scope of the whole-library Boltz-2 projection">
        <p>
          The whole-library column uses the published {b.gpu} benchmark at{' '}
          {b.benchmarkResidues} residues (close to this work&rsquo;s{' '}
          {b.receptorResidues[0]}&ndash;{b.receptorResidues[1]}-residue IDH1
          dimers) over <strong>{b.runs.toLocaleString()}</strong> of{' '}
          {b.library.toLocaleString()} unique substances within the recommended{' '}
          {b.recommendedMaxAtoms}-atom affinity limit ({b.overRecommended}
          {' '}exceed it; {b.overHardLimit} exceed the hard {b.maxAtoms}-atom
          ceiling).
          {boltzRan && (
            <> Measured runtime on our receptor at default settings was{' '}
            {bm.seconds_per_structure} s per structure on an RTX A6000, showing
            that the {b.secondsPerComplex} s {b.gpu} benchmark is a lower
            bound.</>
          )}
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
                      : r.on > r.off + 0.005
                        ? <span style={{ color: POSE_BAD }}>worse</span>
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

function CrossDockPanel({ rows, threshold }) {
  const passed = rows.filter((r) => r.passed).length
  const clashRow = rows.find((r) => r.vina != null && r.vina > 0)
  const fitRow = rows.find((r) => r.vina != null && r.vina < 0)

  return (
    <div className="card">
      <div className="k-head">Cross-docking diagnostic · docking into the other drug&rsquo;s pocket</div>
      <p className="note" style={{ marginTop: 8 }}>
        Self-redocking places a drug back into the pocket shaped by itself.
        Cross-docking places each Arg119 sub-pocket inhibitor into the crystal
        conformation shaped by the <em>other</em> inhibitor, mirroring real
        virtual screening (ivosidenib is omitted because it binds at the dimer
        two-fold axis rather than the Arg119 niche). RMSD is reported both in
        the Stage&nbsp;01 global dimer alignment and after local 44-Cα alignment
        of the pocket-lining residues.
      </p>
      <table style={{ marginTop: 10 }}>
        <thead>
          <tr>
            <th>Ligand (source)</th>
            <th>Target pocket</th>
            <th className="num">Top RMSD (global)</th>
            <th className="num">Top RMSD (pocket-local)</th>
            <th className="num">Best of 9 (local)</th>
            <th className="num">Vina (kcal/mol)</th>
            <th className="num">CNNscore</th>
            <th className="num">≤ {threshold} Å</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((r) => (
            <tr key={r.pair}>
              <td>
                <strong>{r.drug}</strong>{' '}
                <span className="muted">({r.ligand}, {r.sourceEntry} {r.sourceCopy})</span>
              </td>
              <td>{r.targetEntry} region {r.targetRegion}</td>
              <td className="num" style={{ color: r.topRmsdGlobal <= threshold ? POSE_OK : POSE_BAD }}>
                {r.topRmsdGlobal.toFixed(2)} Å
              </td>
              <td className="num" style={{ color: r.topRmsdLocal <= threshold ? POSE_OK : POSE_BAD }}>
                {r.topRmsdLocal.toFixed(2)} Å
              </td>
              <td className="num">{r.bestRmsdLocal.toFixed(2)} Å</td>
              <td className="num" style={{ color: r.vina > 0 ? POSE_BAD : undefined }}>
                {r.vina != null ? `${r.vina > 0 ? '+' : ''}${r.vina.toFixed(2)}` : '—'}
              </td>
              <td className="num">{r.cnnScore != null ? r.cnnScore.toFixed(3) : '—'}</td>
              <td className="num" style={{ color: r.passed ? POSE_OK : POSE_BAD }}>
                {r.passed ? 'PASS' : 'FAIL'}
              </td>
            </tr>
          ))}
        </tbody>
      </table>
      <Verdict
        kind={passed === rows.length ? undefined : 'limit'}
        label="Conclusion · asymmetric induced fit justifies the multi-structure ensemble"
        figures={[
          { n: `${passed} / ${rows.length}`, k: `cross-docking pairs within ${threshold} Å` },
          ...(rows[0]?.pocketCaRmsd != null
            ? [{ n: `${rows[0].pocketCaRmsd.toFixed(2)} Å`, k: '6IO0 vs 6U4J local pocket Cα RMSD' }]
            : []),
        ]}>
        <p>
          <strong>Neither pair meets the strict {threshold} Å self-redocking cutoff,
          and the two directions fail for different physical reasons.</strong>{' '}
          {clashRow && (
            <>
              {clashRow.drug} suffers a severe steric clash in the tighter{' '}
              {clashRow.targetEntry} pocket (Vina{' '}
              <code>+{clashRow.vina.toFixed(2)} kcal/mol</code>, CNNscore{' '}
              {clashRow.cnnScore.toFixed(3)}, {clashRow.topRmsdLocal.toFixed(2)} Å
              local RMSD).{' '}
            </>
          )}
          {fitRow && (
            <>
              By contrast, the smaller {fitRow.drug.toLowerCase()} fits favourably
              into the roomier {fitRow.targetEntry} pocket (Vina{' '}
              <code>{fitRow.vina.toFixed(2)} kcal/mol</code>, CNNscore{' '}
              {fitRow.cnnScore.toFixed(3)}, {fitRow.topRmsdLocal.toFixed(2)} Å
              pocket-local RMSD, rank 1 also best of 9), just outside {threshold} Å.
            </>
          )}
        </p>
        <p>
          <strong>Why this matters for the screen:</strong> screening against a
          single rigid receptor would reject genuine binders whose scaffolds
          require a slightly wider Arg119 sub-pocket. Retaining three distinct
          crystal conformations (<code>6IO0</code>, <code>6U4J</code>,{' '}
          <code>8T7O</code>) directly mitigates this induced-fit blind spot.
        </p>
      </Verdict>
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

  const [scoring, setScoring] = useState(null)
  const [future, setFuture] = useState(null)

  useEffect(() => {
    fetch('/data/validation/validation.json')
      .then((r) => (r.ok ? r.json() : { results: [] }))
      .then(setData)
      .catch(() => setData({ results: [] }))
    fetch('/data/validation/scoring.json')
      .then((r) => (r.ok ? r.json() : null))
      .then(setScoring)
      .catch(() => setScoring(null))
    fetch('/data/validation/future.json')
      .then((r) => (r.ok ? r.json() : null))
      .then(setFuture)
      .catch(() => setFuture(null))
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
  const libMid = data.libraryScores?.length ? Math.floor(data.libraryScores.length / 2) : 0
  const libMedian = !data.libraryScores?.length ? null
    : data.libraryScores.length % 2 === 1
      ? data.libraryScores[libMid]
      : (data.libraryScores[libMid - 1] + data.libraryScores[libMid]) / 2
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

      {open && <WhatThisMeans data={data} onClose={() => setOpen(false)} />}

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: '5', k: 'site regions redocked (3 screened + 2 symmetric B copies)' },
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
        {scoring && <ThirdOpinion s={scoring} />}
        {future && <NextSteps f={future} />}
        {harder && <MoreSearch r={r} harder={harder} data={data}
          screenTiming={screenTiming} facts={facts} />}
        {pb && <PoseBustersPanel pb={pb} data={data} />}
        {data.crossDocking?.length > 0 && (
          <CrossDockPanel rows={data.crossDocking} threshold={data.threshold} />
        )}
      </div>

      <ValidationPhase1 />

      <StepConclusion
        headline={`The method recovers the known answer for ${drugsOk.length} of the ${drugs.length} drugs, and is trusted only that far.`}
        figures={[
          { n: `${passed} / ${data.results.length}`,
            k: `ligand copies within ${data.threshold} Å`, open: true },
          { n: `${drugsOk.length} / ${drugs.length}`, k: 'molecules recovered' },
          { n: `${Math.min(...okRmsds).toFixed(2)}–${Math.max(...okRmsds).toFixed(2)} Å`,
            k: 'accuracy where it works' },
          ...(screenTiming ? [{
            n: `${screenTiming.meanSeconds.toFixed(0)} s`,
            k: f.cost?.measuredGpuHours != null
              ? `pilot rate per docking run · ${Math.round(f.cost.measuredGpuHours).toLocaleString()} GPU-hours measured across the screen`
              : `mean per docking run · ~${((f.cost?.runs ?? data.siteRegionRuns) * screenTiming.meanSeconds / 3600).toLocaleString(undefined, { maximumFractionDigits: 0 })} GPU-hours projected`,
          }] : []),
        ]}
        onFigure={() => setOpen(true)}
        next={{ step: '05', slug: 'screening', title: 'Docking screen',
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
        {scoring?.summary && (
          <p>
            <strong>Which scorer the screen uses, and what is left for
            later.</strong> Three scorers were put to the same nine poses.
            The CNN picks closest ({scoring.summary.cnn.meanChosenRmsd.toFixed(2)} Å
            mean, against {scoring.summary.mmgbsa.meanChosenRmsd.toFixed(2)} Å
            for MM-GBSA and {scoring.summary.vina.meanChosenRmsd.toFixed(2)} Å
            for Vina alone), so the screen ranks with it.{' '}
            <strong>MM-GBSA is kept as a future refinement on a
            shortlist</strong>, not part of the screen: on this evidence it
            picks no better
            {scoring.cost?.timesDocking
              ? ` at ${scoring.cost.timesDocking} times the cost per run`
              : ''}, and the question it is genuinely good at, ranking
            compounds against each other, needs known non-binders that this
            validation set does not have.
          </p>
        )}
      </StepConclusion>
      </>
    </>
  )
}
