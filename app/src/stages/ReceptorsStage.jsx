import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'
import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'
import Modal from '../components/Modal.jsx'

const CHAIN_A = '#7E8CA0'
const CHAIN_B = '#C9A978'
// Drawing the drug, the cofactor and the buffer in one colour is what makes a
// correct box look wrong: NADP is far larger than any of these drugs and lies
// outside every site region by design, so an undifferentiated orange invites
// the reading that the box has missed its ligand.
const LIGAND = '#E07A2F'
const ROLE_COLOUR = { drug: '#E07A2F', cofactor: '#2A9D8F', buffer: '#9A9A93' }
const ROLE_LABEL = { drug: 'drug', cofactor: 'cofactor', buffer: 'buffer / ion' }
const RES132 = '#C62828'
const BOX_COLOUR = { A: '#2A9D8F', B: '#1F4E79', X: '#C62828', M: '#8D8B84' }

// The 12 edges of a cube, as index pairs into the 8 corners. The corner order
// is the sign pattern (-,-,-), (-,-,+), (-,+,-), ... so two corners share an
// edge exactly when they differ in one coordinate.
const EDGES = []
for (let i = 0; i < 8; i++) {
  for (let j = i + 1; j < 8; j++) {
    const d = (i ^ j)
    if (d === 1 || d === 2 || d === 4) EDGES.push([i, j])
  }
}

/**
 * The dimer with its search regions drawn.
 *
 * Boxes are drawn from their eight exported corners, not from a centre and a
 * side. These cubes are rotated, so an axis-aligned box built from centre and
 * side would show the wrong region and would show it convincingly.
 */
function StructureView({ entry, regions, markers, visible, selected, onSelect }) {
  const host = useRef(null)
  const viewer = useRef(null)
  const pdbCache = useRef({})
  const lastEntry = useRef(null)
  const [state, setState] = useState('loading')
  const [attempt, setAttempt] = useState(0)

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
    if (!host.current) return
    if (!viewer.current) {
      viewer.current = $3Dmol.createViewer(host.current, {
        backgroundColor: 'white',
        antialias: true,
      })
    }
    const v = viewer.current
    let cancelled = false

    const draw = (pdb) => {
      if (cancelled) return
      const shouldZoom = lastEntry.current !== entry
      lastEntry.current = entry
      v.clear()
      v.addModel(pdb, 'pdb')
      v.setStyle({ chain: 'A' }, { cartoon: { color: CHAIN_A, opacity: 0.75 } })
      v.setStyle({ chain: 'B' }, { cartoon: { color: CHAIN_B, opacity: 0.75 } })
      const groups = markers?.hetGroups || []
      groups.forEach((g) => {
        const sel = { chain: g.chain, resi: g.resseq, resn: g.resname }
        const isSel = selected && selected.label === g.label
        v.addStyle(sel, {
          stick: {
            radius: isSel ? 0.26 : 0.16,
            color: ROLE_COLOUR[g.role] || LIGAND,
          },
        })
        v.setClickable(sel, true, () => onSelect(g))
        v.setHoverable(sel, true,
          (atom, vw) => {
            vw.addLabel(`${g.name} (${g.label}) · ${ROLE_LABEL[g.role]}`, {
              position: atom, backgroundColor: 'black', fontSize: 12,
              backgroundOpacity: 0.75,
            })
            vw.render()
          },
          (atom, vw) => { vw.removeAllLabels(); vw.render() })
      })

      ;(markers?.residue132 || []).forEach((a) => {
        v.addSphere({
          center: { x: a.xyz[0], y: a.xyz[1], z: a.xyz[2] },
          radius: 0.55, color: RES132,
        })
      })

      regions.forEach((reg) => {
        if (!visible[reg.region]) return
        const c = reg.corners
        EDGES.forEach(([i, j]) => {
          v.addLine({
            start: { x: c[i][0], y: c[i][1], z: c[i][2] },
            end: { x: c[j][0], y: c[j][1], z: c[j][2] },
            color: BOX_COLOUR[reg.region] || '#333',
            linewidth: 2,
          })
        })
      })

      if (shouldZoom) v.zoomTo()
      v.render()
      setState('ready')
    }

    const load = async () => {
      let pdb = pdbCache.current[entry]
      if (!pdb) {
        setState('loading')
        const response = await fetch(`./data/receptors/structures/${entry}.pdb`)
        if (!response.ok) throw new Error(`HTTP ${response.status}`)
        pdb = await response.text()
        if (!/^ATOM  /m.test(pdb)) throw new Error('Invalid PDB')
        pdbCache.current[entry] = pdb
      }
      draw(pdb)
    }
    load().catch(() => {
      if (cancelled) return
      delete pdbCache.current[entry]
      lastEntry.current = null
      setState('error')
    })

    return () => { cancelled = true }
  }, [entry, JSON.stringify(visible), regions.length,
      selected?.label, markers, attempt])

  useEffect(() => {
    if (!host.current) return
    const ro = new ResizeObserver(() => {
      if (viewer.current) { viewer.current.resize(); viewer.current.render() }
    })
    ro.observe(host.current)
    return () => ro.disconnect()
  }, [])

  return (
    <div className="viewer" style={{ height: 460 }}>
      <div ref={host} style={{ position: 'absolute', inset: 0 }} />
      {state === 'loading' && <div className="viewer-empty">Loading structure…</div>}
      {state === 'error' && <div className="viewer-empty" role="alert">
        <div><p>Could not display {entry.toUpperCase()}. Check that the local server is running.</p>
          <button className="tab" onClick={() => setAttempt(n => n + 1)}>Retry structure</button>
        </div>
      </div>}
    </div>
  )
}

/** The four headline statistics, each openable for how it was arrived at. */
const STATS = [
  {
    id: 'structures',
    value: (d) => d.entries.length,
    label: () => 'structures prepared',
    title: 'Deposited structures',
    subtitle: 'Which entries, and why these',
  },
  {
    id: 'regions',
    value: (d) => d.regions.length,
    label: () => 'search regions built',
    title: 'Candidate search regions',
    subtitle: 'Four positions per structure, and how each is sized',
  },
  {
    id: 'transplanted',
    value: (d) => d.regions.filter((r) => r.provenance === 'transplanted').length,
    label: () => 'centres transplanted by superposition',
    title: 'Transplanted centres',
    subtitle: 'How a centre moves from one structure to another',
  },
  {
    id: 'residue132',
    value: (d) => d.regions.filter(
      (r) => r.region !== 'M' && r.contents.residue132 > 0).length,
    label: (d) => `site regions containing residue ${d.excludedResidue}`,
    title: `Residue ${132} is outside every site region`,
    subtitle: 'The exclusion rule, and why the test is strict',
  },
]

function StatDetail({ id, data }) {
  const res = data.excludedResidue

  if (id === 'structures') {
    return (
      <>
        <p>
          The binding site is the allosteric pocket at the <strong>dimer
          interface</strong>, settled in chapter 2 §2.11 rather than here.
          What this stage decides is which deposited entries represent it.
        </p>
        <table>
          <thead>
            <tr><th>Entry</th><th>Variant</th><th className="num">Resolution</th>
              <th>Drug</th><th>Role</th></tr>
          </thead>
          <tbody>
            {data.entries.map((e) => (
              <tr key={e.id}>
                <td>{e.id.toUpperCase()}</td>
                <td>{e.variant}</td>
                <td className="num">{e.resolution} Å</td>
                <td>{e.drug}</td>
                <td>{e.role}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <h3>Why more than one</h3>
        <p>
          The pocket superposes <em>worse</em> than the protein containing it:
          local RMSD over the pocket-lining Cα exceeds the global RMSD for
          both comparators. The interface site is the most variable part of
          the structure, so one receptor conformation cannot represent it.
        </p>
        <p>
          Only 6IO0 is the R132C mutant this work targets. The other two are
          R132H, admissible as proxies because the pocket lies away from the
          substituted residue, which is Deng&rsquo;s published reason one
          pocket serves R132C, R132G and R132H alike. That is an argument,
          not an assumption, and it is written down rather than relied on
          silently.
        </p>
        <h3>What was stripped, and what was not</h3>
        <p>
          Glycerol, citrate and chloride are crystallisation additives and
          are removed. The <strong>cofactor stays</strong>: NADP is part of
          the working enzyme and occupies real volume. <strong>Waters are
          discarded</strong>: a conserved water reflects
          the hydration shell of its co-crystallised ligand and would impose
          that hydration pattern on unrelated library compounds.
        </p>
        <h3>Why 6VEI is deliberately withheld</h3>
        <p>
          A fourth high-resolution structure exists: <strong>6VEI</strong>{' '}
          (vorasidenib bound to IDH1 R132H). It is deliberately held
          out of the receptor set so that vorasidenib remains a genuine
          out-of-structure prediction rather than co-crystal recall.
        </p>
        <p className="note">
          Ligand codes are never assumed from the entry. Groups are listed,
          solvent and cofactor discarded, the drug-sized organic group taken,
          and its identity then confirmed against <code>HETNAM</code> and the
          title in the file itself.
        </p>
      </>
    )
  }

  if (id === 'regions') {
    const byEntry = data.entries.map((e) => ({
      entry: e.id,
      regions: data.regions.filter((r) => r.entry === e.id),
    }))
    return (
      <>
        <p>
          Four positions per structure, so that a score from one structure
          can be compared with a score from another. Every structure gets all
          four even where its own drug occupies only some of them.
        </p>
        <h3>The four positions</h3>
        <table>
          <tbody>
            <tr><td><strong>A</strong> and <strong>B</strong></td>
              <td>The two symmetry-equivalent allosteric sub-pockets. IDH1
                works as a dimer of identical chains, so the interface
                carries the pocket twice.</td></tr>
            <tr><td><strong>X</strong></td>
              <td>The axis position, where ivosidenib sits: centrally between
                the subunits rather than in either sub-pocket. Without it, a
                box built on A or B misses where an approved drug actually
                binds.</td></tr>
            <tr><td><strong>M</strong></td>
              <td>The union of A, B and X. A comparison object, not a site
                definition.</td></tr>
          </tbody>
        </table>
        <h3>How A, B and X are sized</h3>
        <p>
          <code>side = 2 × min<sub>j</sub> ‖a<sub>j</sub> − c‖₂</code> over the
          heavy atoms of residue {res} in both chains. A cube can be rotated,
          and whether an atom falls inside depends on orientation, so size and
          orientation are one problem rather than two. Because the Chebyshev
          norm never exceeds the Euclidean one, no rotation can push an atom
          further from the centre than its own distance; the bound is reached
          by rotating so the nearest atom points straight out of a face.
        </p>
        <p>
          Confirmed, not just derived: two independent quasi-random searches
          over SO(3), 400,000 orientations each by Hammersley and Sobol
          sequences mapped to rotations by Shoemake&rsquo;s method. Both agree
          with the analytic value. Exceeding it would mean the formula is
          wrong; falling well short would mean the search is too sparse.
        </p>
        <h3>Why the cube, and why M is not one</h3>
        <p>
          A, B and X <strong>must</strong> be cubes. With three independent
          side lengths there is no largest box at all: one axis can grow
          without limit along any direction holding no residue-{res} atom. The
          cube collapses the problem to a single free number, and that is what
          makes the analytic ceiling exist. M is a union rather than an
          optimisation, so nothing forces its sides to agree, and gnina takes
          them independently.
        </p>
        <h3>The tie-break</h3>
        <p>
          One constraint is active, so many rotations tie on size and differ
          only in what else they enclose. Resolved in a fixed order, frozen
          before any result was looked at: fewest atoms of the other ligand
          copy, then fewest waters, then lowest spin angle for determinism.
          The cofactor is deliberately <em>not</em> a criterion, being real
          volume either way; its count is reported, never selected on.
        </p>
        <h3>What was built</h3>
        {byEntry.map(({ entry, regions }) => (
          <table key={entry} style={{ marginBottom: 12 }}>
            <thead>
              <tr><th>{entry.toUpperCase()}</th><th className="num">Side</th>
                <th className="num">Spin</th><th>Centre</th></tr>
            </thead>
            <tbody>
              {regions.map((r) => (
                <tr key={r.region}>
                  <td>Region {r.region}</td>
                  <td className="num">
                    {r.cubic ? `${r.side} Å`
                      : r.sides.map((v) => v.toFixed(1)).join(' × ') + ' Å'}
                  </td>
                  <td className="num">{r.region === 'M' ? '—' : `${r.spin}°`}</td>
                  <td>{r.provenance}</td>
                </tr>
              ))}
            </tbody>
          </table>
        ))}
        <p className="note">
          Before any of these were built, the code had to reproduce two 6IO0
          boxes computed independently in earlier work, to pre-registered
          values: centre, side, limiting atom, headroom and every contents
          count. That is a gate, not a report. Had it failed, none of the ten
          remaining boxes would have been built, because the same code would
          have built them wrong.
        </p>
      </>
    )
  }

  if (id === 'transplanted') {
    const moved = data.regions.filter((r) => r.provenance === 'transplanted')
    return (
      <>
        <p>
          Each structure needs all four positions, but each structure only
          shows the ones its own drug occupies. 6IO0 and 6U4J have no
          ivosidenib, so they have no native X; 8T7O&rsquo;s single copy sits
          on the axis, so it has no native A or B. Those centres are carried
          across by superposing the structures.
        </p>
        <h3>How the superposition is done</h3>
        <p>
          Kabsch fit on the <strong>dimer</strong> Cα, not one chain, because
          the site spans the interface. The rotation is checked for{' '}
          <code>det(R) = +1</code> so the SVD cannot return a reflection,
          which would fit the mirror image of the protein.
        </p>
        <p>
          A homodimer admits <strong>two</strong> chain assignments, and the
          choice propagates into every distance measured afterwards, so both
          are computed and reported. A <em>pocket-local</em> RMSD is reported beside the global
          one, because a centroid offset means little against a whole-protein
          fit.
        </p>
        <h3>What moved, and what it cost</h3>
        <table>
          <thead>
            <tr><th>Region</th><th>From</th><th className="num">RMSD carried</th></tr>
          </thead>
          <tbody>
            {moved.map((r) => (
              <tr key={`${r.entry}${r.region}`}>
                <td>{r.entry.toUpperCase()} · {r.region}</td>
                <td>{r.source}</td>
                <td className="num">{r.rmsdCarried} Å</td>
              </tr>
            ))}
          </tbody>
        </table>
        <p>
          A transplanted centre is <strong>not the same kind of object</strong>{' '}
          as a native one. It carries the superposition error shown above,
          which a native centre does not, and each region in the panel states
          which it is. The box is still sized natively, from that
          structure&rsquo;s own residue {res}: only the centre is borrowed.
        </p>
      </>
    )
  }

  if (id === 'residue132') {
    const site = data.regions.filter((r) => r.region !== 'M')
    const m = data.regions.filter((r) => r.region === 'M')
    return (
      <>
        <p>
          Residue {res} is the substituted residue: the mutation that causes
          the disease. Chapter 2 §2.11 argues the allosteric pocket is
          selective <em>because</em> it lies away from it, so a search region
          enclosing it would let a pose sit at the catalytic site and still be
          scored as allosteric. Keeping it out is what the box rule is for.
        </p>
        <h3>The result</h3>
        <p>
          All <strong>{site.length} site regions</strong> contain zero atoms
          of residue {res}, in both chains. This is not a target that was
          aimed at and hit; it is the definition of the side length, so a
          non-zero value here would mean the implementation is broken.
        </p>
        <h3>Why the test is strict</h3>
        <p>
          The optimum lies <em>on the boundary</em>: the limiting heavy atom of
          residue {res} sits exactly on a face of the optimal cube. Containment
          is therefore tested strictly (<code>&lt;</code> rather than{' '}
          <code>≤</code>), with a 10⁻⁹ Å boundary tolerance far below atomic
          scale so the limiting atom on the face is separated cleanly from true
          interior atoms.
        </p>
        <p>
          Because the box rule is defined on heavy atoms, hydrogens added to
          His132 during protonation can protrude slightly. The guard against a docked pose reaching
          residue {res} is therefore the post-docking {data.contactCutoff} Å heavy-atom contact
          rule, not the search box alone.
        </p>
        <h3>Why M is not counted here</h3>
        <p>
          The {m.length} M regions <em>do</em> contain residue {res} ({m.map(
            (r) => r.contents.residue132).join(', ')} atoms), and that is
          forced rather than chosen. A and B are each the largest cube on
          their centre that keeps residue {res} out, so each touches it on a
          face, and they lie on opposite sides of it. Any single region
          covering both must contain it.
        </p>
        <p>
          So for M, residue {res} is kept out of the ranking by the{' '}
          <strong>pose rule</strong> and not by the box: a pose is classified
          by its contacts after docking, and anything within {data.contactCutoff} Å of residue
          {' '}{res} is catalytic. A pose qualifying as both allosteric and
          catalytic is flagged for inspection, never silently assigned.
        </p>
      </>
    )
  }
  return null
}

export default function ReceptorsStage({ stage, onOpen, ready, facts }) {
  const [data, setData] = useState(null)
  const [entry, setEntry] = useState(null)
  const [attempt, setAttempt] = useState(0)
  const [failed, setFailed] = useState(false)
  const [visible, setVisible] = useState({})
  const [selected, setSelected] = useState(null)
  const [open, setOpen] = useState(null)

  useEffect(() => {
    const controller = new AbortController()
    fetch('./data/receptors/receptors.json', { signal: controller.signal })
      .then((r) => {
        if (!r.ok) throw new Error(`HTTP ${r.status}`)
        return r.json()
      })
      .then((d) => {
        if (controller.signal.aborted) return
        const initial = d.entries.find(e => e.role === 'primary') || d.entries[0]
        if (!initial || !d.regions?.length || !d.markers?.[initial.id]) throw new Error('Invalid receptor export')
        const v = {}
        d.regions.forEach((r) => { v[r.region] = true })
        setEntry(initial.id)
        setVisible(v)
        setData(d)
      })
      .catch(() => { if (!controller.signal.aborted) setFailed(true) })
    return () => controller.abort()
  }, [attempt])

  if (failed) return <div className="card" role="alert">
    <h1>{stage.title}</h1>
    <p>Could not load the receptor data. Check that the local server is running and the receptor export is available.</p>
    <button className="tab" onClick={() => { setFailed(false); setAttempt(n => n + 1) }}>Retry loading receptors</button>
  </div>
  if (!data) return <p className="muted">Loading…</p>

  const regions = data.regions.filter((r) => r.entry === entry)

  // Which (entry, region) pairs the screen runs in. Read from the exported
  // config rather than listed here, so the viewer cannot drift from the
  // decision the pipeline acts on.
  const screened = new Set(
    (data.screenRegions || []).map((x) => `${x.entry}:${x.region}`))
  const isScreened = (e, region) => screened.has(`${e}:${region}`)
  const info = data.entries.find((e) => e.id === entry)

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: data.entries.length, k: 'PDB entries, fetched and hashed' },
        { n: data.entries.filter(e => e.variant === 'R132C').length, k: 'carrying R132C, the target variant' },
        { n: data.entries.filter(e => e.variant === 'R132H').length, k: 'carrying R132H, used as proxies' },
        { n: `pH ${facts.protonation.ph}`, k: 'intracellular chondrocyte, PROPKA' },
      ]}>
      <p>
        Waters are discarded and buffers stripped; the NADPH cofactor is kept,
        because it occupies real volume next to the site. Each focused region is the
        largest box on its centre, in any orientation, that keeps residue 132
        outside.
      </p>
      </Inputs>

      <Band hint="three per structure, plus their union">Analysis</Band>

      {open && (
        <Modal title={STATS.find((s) => s.id === open).title}
          subtitle={STATS.find((s) => s.id === open).subtitle}
          onClose={() => setOpen(null)}>
          <StatDetail id={open} data={data} />
        </Modal>
      )}

      <div className="tabs" style={{ marginBottom: 16 }}>
        {data.entries.map((e) => (
          <button key={e.id}
            className={`tab ${e.id === entry ? 'active' : ''}`}
            onClick={() => { setEntry(e.id); setSelected(null) }}>
            {e.id.toUpperCase()} · {e.variant}
          </button>
        ))}
      </div>

      <div className="browser" style={{ gridTemplateColumns: '1fr 340px' }}>
        <div>
          <StructureView entry={entry} regions={regions}
            markers={data.markers?.[entry]} visible={visible}
            selected={selected} onSelect={setSelected} />
          <div className="legend">
            <span><i style={{ background: CHAIN_A }} />chain A</span>
            <span><i style={{ background: CHAIN_B }} />chain B</span>
            <span><i style={{ background: ROLE_COLOUR.drug }} />drug</span>
            <span><i style={{ background: ROLE_COLOUR.cofactor }} />cofactor</span>
            <span><i style={{ background: ROLE_COLOUR.buffer }} />buffer / ion</span>
            <span><i style={{ background: RES132 }} />residue {data.excludedResidue}</span>
          </div>
          <p className="note" style={{ marginTop: 6 }}>
            Click any molecule to see what it is and which regions hold it.
          </p>
          {regions.length > 0 && (
            <div className="toggles">
              {regions.map((r) => (
                <label key={r.region}>
                  <input type="checkbox" checked={!!visible[r.region]}
                    onChange={(e) =>
                      setVisible({ ...visible, [r.region]: e.target.checked })} />
                  <i style={{
                    display: 'inline-block', width: 11, height: 11,
                    borderRadius: 3, background: BOX_COLOUR[r.region],
                  }} />
                  region {r.region}
                </label>
              ))}
            </div>
          )}
          {regions.length === 0 && (
            <p className="note">No regions built for this structure yet.</p>
          )}
          <p className="note">
            Region <strong>M</strong> is the union of A, B and X: the smallest
            axis-aligned box containing all three, and nothing more. It is
            rectangular, not cubic. A, B and X have to be cubes, because their
            rule maximises over rotations and only a cube makes
            &ldquo;largest box excluding this atom&rdquo; a well-posed problem
            with a single free number. M is a union rather than an
            optimisation, so nothing forces its three sides to agree, and
            gnina takes them independently. It
            encloses residue {data.excludedResidue}, and that is forced rather
            than chosen. A and B are each the largest cube on their own centre
            that keeps residue {data.excludedResidue} out, so each touches it
            on a face, and they lie on opposite sides of it. Any single region
            covering both must therefore contain it. A, B and X stay the site
            definitions; a pose found in M is classified afterwards by the
            contact rule, not by the box.
          </p>
        </div>

        <div style={{ display: 'grid', gap: 14 }}>
          <div className="card">
            <div className="k-head">Molecules in this structure</div>
            <table style={{ marginTop: 6 }}>
              <tbody>
                {(data.markers?.[entry]?.hetGroups || []).map((g) => (
                  <tr key={g.label}
                    onClick={() => setSelected(
                      selected?.label === g.label ? null : g)}
                    style={{
                      cursor: 'pointer',
                      fontWeight: selected?.label === g.label ? 600 : 400,
                    }}>
                    <td>
                      <i style={{
                        display: 'inline-block', width: 9, height: 9,
                        borderRadius: 2, marginRight: 7,
                        background: ROLE_COLOUR[g.role],
                      }} />
                      {g.name}
                      <div className="muted"
                        style={{ fontSize: 11.5, marginLeft: 16 }}>
                        {g.label}
                      </div>
                    </td>
                    <td className="num">{ROLE_LABEL[g.role]}</td>
                    <td className="num">{g.atoms}</td>
                  </tr>
                ))}
              </tbody>
            </table>

            {selected && (
              <>
                <div className="props" style={{ marginTop: 12 }}>
                  {regions.map((r) => (
                    <div className="prop" key={r.region}>
                      <div className="k">In {r.region}</div>
                      <div className="v">
                        {selected.inside[r.region]} / {selected.atoms}
                      </div>
                    </div>
                  ))}
                </div>
                <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                  <strong>{selected.name}</strong>, as {selected.label}.{' '}
                  {selected.role === 'drug' && (
                    <>This is the deposited drug. Its own sub-pocket region
                    holds all {selected.atoms} of its atoms; the other regions
                    are centred elsewhere and are not expected to.</>
                  )}
                  {selected.role === 'cofactor' && (
                    <>NADP is the enzyme&rsquo;s cofactor, not a ligand of the
                    allosteric site. It is much larger than any of these drugs
                    and sits outside every site region by design, which is what
                    makes it look, at a glance, as though a box has missed its
                    ligand.</>
                  )}
                  {selected.role === 'buffer' && (
                    <>Crystallisation additive, not part of the biology. It is
                    stripped before docking.</>
                  )}
                </p>
              </>
            )}
            {!selected && (
              <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                Pick a row, or click a molecule in the viewer.
              </p>
            )}
          </div>

          {info && (
            <div className="card">
              <div className="k-head">{info.id.toUpperCase()} · {info.variant}</div>
              <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
                {info.title}
              </p>
              <table>
                <tbody>
                  <tr><td>Resolution</td><td className="num">{info.resolution} Å</td></tr>
                  <tr><td>Role</td><td className="num">{info.role}</td></tr>
                  <tr><td>Ligand</td><td className="num">{info.ligand}</td></tr>
                  <tr><td>Copies</td><td className="num">{info.copies.length}</td></tr>
                  <tr><td>Entry revision</td><td className="num">{info.revision}</td></tr>
                </tbody>
              </table>
            </div>
          )}

        </div>
      </div>

      {info && (
        <h2 style={{ fontSize: 15, margin: '26px 0 2px' }}>
          The four regions built on {info.id.toUpperCase()}
        </h2>
      )}
      <p className="muted" style={{ fontSize: 12.5, margin: '0 0 12px' }}>
        A region is the largest box on its centre, in any orientation, that
        keeps residue {data.excludedResidue} outside. Its size is therefore
        set by how close that residue is, not chosen. Side by side, because
        the question this table answers is how they differ.
      </p>
      <table>
        <thead>
          <tr>
            <th>Region</th><th>Centre</th>
            <th className="num">Side</th><th>Limited by</th>
            <th className="num">Own ligand</th><th className="num">Other copy</th>
            <th className="num">NADPH</th><th className="num">Waters</th>
            <th className="num">Residues</th>
            <th className="num">Res {data.excludedResidue}</th>
            <th></th>
          </tr>
        </thead>
        <tbody>
          {regions.map((r) => (
            <tr key={r.region}>
              <td>
                <i style={{
                  display: 'inline-block', width: 9, height: 9, borderRadius: 2,
                  background: BOX_COLOUR[r.region], marginRight: 7,
                }} />
                {r.region}
              </td>
              <td className="muted" style={{ fontSize: 12 }}>
                {r.region === 'M' ? 'union of A, B and X'
                  : r.provenance === 'native' ? 'native'
                    : `from ${r.source} (${r.rmsdCarried} Å)`}
              </td>
              <td className="num">
                {r.cubic ? Number(r.side).toFixed(2)
                  : r.sides.map((v) => v.toFixed(1)).join('×')} Å
              </td>
              <td className="muted" style={{ fontSize: 12 }}>
                {r.region === 'M' ? 'not sized by the rule'
                  : `${r.limitingAtom} at ${Number(r.limitingDistance).toFixed(2)} Å`}
              </td>
              <td className="num">{r.contents.ownLigand}</td>
              <td className="num">{r.contents.otherCopy}</td>
              <td className="num">{r.contents.nadph}</td>
              <td className="num">{r.contents.waters}</td>
              <td className="num">{r.contents.proteinResidues}</td>
              <td className="num"
                style={{ color: r.contents.residue132 > 0 ? 'var(--warn)' : undefined }}>
                {r.contents.residue132}
              </td>
              <td>
                <span className={`chip ${isScreened(entry, r.region) ? 'on' : ''}`}>
                  {isScreened(entry, r.region) ? 'used' : 'not used'}
                </span>
              </td>
            </tr>
          ))}
        </tbody>
      </table>
      <p className="note">
        <strong>A, B and X are cubes; M is not.</strong> The first three are
        sized by maximising over rotations, which only makes sense for a cube.
        M is the smallest box containing all three, so nothing forces its
        sides to agree. M is also the only one that contains residue{' '}
        {data.excludedResidue}, and that is forced rather than chosen: A and B
        each touch that residue on a face and lie on opposite sides of it, so
        any region covering both must enclose it.
      </p>

      {data.superpositionRows?.length > 0 && (
        <div className="card">
              <div className="k-head">Superposition onto 6IO0</div>
              <table style={{ marginTop: 6 }}>
                <thead>
                  <tr><th>Fit</th><th className="num">Global</th><th className="num">Pocket</th></tr>
                </thead>
                <tbody>
              {data.superpositionRows.map((s, i) => (
                    <tr key={i} style={{ opacity: s.used === '1' ? 1 : 0.5 }}>
                      <td>{s.mobile} {s.chain_mapping}</td>
                      <td className="num">{s.global_rmsd_A}</td>
                      <td className="num">{s.pocket_rmsd_A}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <Verdict label="Conclusion · one conformation is not enough">
                <p>
                  <strong>The pocket superposes worse than the protein
                    containing it, in both cases.</strong> The site is the most
                  variable part of the structure, not the most conserved.
                </p>
                <p>
                  That is the holo bias as a measurement rather than a caveat,
                  and it is why the screen keeps three structures instead of
                  picking the best one. Greyed rows are the chain mapping not
                  used.
                </p>
              </Verdict>
            </div>
          )}

      <StepConclusion
        headline={`${data.entries.length} receptors prepared and ${data.regions.length} candidate regions built.`}
        figures={STATS.map((st) => ({
          n: st.value(data), k: st.label(data), open: st.id,
        }))}
        onFigure={setOpen}
        next={{ step: '02', slug: 'library', title: 'The drug library',
                ready: ready?.has('library') }}
        onOpen={onOpen}>
        <p>
          Each structure gives two copies of the Arg119 sub-pocket, the
          position ivosidenib occupies on the two-fold axis, and a fourth
          region covering all three. Which of them the screen actually needs
          is assessed in Step 03.
        </p>
      </StepConclusion>
    </>
  )
}
