import Verdict from '../components/Verdict.jsx'
import { Band, Inputs } from '../components/StepFrame.jsx'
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
  const [loading, setLoading] = useState(true)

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
    setLoading(true)

    fetch(`/data/receptors/structures/${entry}.pdb`)
      .then((r) => r.text())
      .then((pdb) => {
        if (cancelled) return
        v.clear()
        v.addModel(pdb, 'pdb')
        v.setStyle({ chain: 'A' }, { cartoon: { color: CHAIN_A, opacity: 0.75 } })
        v.setStyle({ chain: 'B' }, { cartoon: { color: CHAIN_B, opacity: 0.75 } })
        // One selection per heteroatom group, so each can carry its own
        // colour and its own click handler. Selecting by residue name alone
        // would merge the two copies of the drug into one object.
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
                position: atom, backgroundColour: 'black', fontSize: 12,
                backgroundOpacity: 0.75,
              })
              vw.render()
            },
            (atom, vw) => { vw.removeAllLabels(); vw.render() })
        })

        // Residue 132, the one every box must exclude.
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

        v.zoomTo()
        v.render()
        setLoading(false)
      })

    return () => { cancelled = true }
  }, [entry, JSON.stringify(visible), regions.length,
      selected?.label, markers])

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
      {loading && <div className="viewer-empty">Loading structure…</div>}
    </div>
  )
}

/** The four headline statistics, each openable for how it was arrived at. */
const STATS = [
  {
    id: 'structures',
    value: (d) => d.entries.length,
    label: () => 'structures prepared',
    title: 'Three deposited structures',
    subtitle: 'Which entries, and why these',
  },
  {
    id: 'regions',
    value: (d) => `${d.regions.length} / 12`,
    label: () => 'search regions built',
    title: 'Twelve search regions',
    subtitle: 'Four positions per structure, and how each is sized',
  },
  {
    id: 'transplanted',
    value: (d) => d.regions.filter((r) => r.provenance === 'transplanted').length,
    label: () => 'centres transplanted by superposition',
    title: 'Four transplanted centres',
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
          the working enzyme and occupies real volume. Waters are a decision
          rather than a default, because five bridge ligand to protein and
          three of those positions recur in both subunits.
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
                  <td className="num">{r.provenance}</td>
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
          are computed and reported. For 6U4J they differ by only 0.25 Å, so
          the choice is close to arbitrary and saying so is part of the
          result. A <em>pocket-local</em> RMSD is reported beside the global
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
          The optimum lies <em>on the boundary</em>: the limiting atom sits
          exactly on a face of the best cube. Containment is therefore tested
          with <code>&lt;</code> and not <code>≤</code>. An earlier pass used{' '}
          <code>≤</code> and reported the optimal box as violating its own
          constraint.
        </p>
        <p>
          There is a tolerance of 10⁻⁹ Å on the face, chosen from measurement
          rather than taste. At the optimum the limiting atom&rsquo;s distance
          equals the half-side to about 10⁻¹⁵ Å, so which side of the
          comparison it falls on is decided by rounding: 6IO0 rounded outside,
          6U4J&rsquo;s region B rounded inside and reported residue {res}{' '}
          enclosed by a box defined to exclude it. The next nearest atom there
          is 0.49 Å clear, so any tolerance far below atomic scale separates
          the boundary from a real containment.
        </p>
        <h3>Why M is not counted here</h3>
        <p>
          The three M regions <em>do</em> contain residue {res} ({m.map(
            (r) => r.contents.residue132).join(', ')} atoms), and that is
          forced rather than chosen. A and B are each the largest cube on
          their centre that keeps residue {res} out, so each touches it on a
          face, and they lie on opposite sides of it. Any single region
          covering both must contain it.
        </p>
        <p>
          So for M, residue {res} is kept out of the ranking by the{' '}
          <strong>pose rule</strong> and not by the box: a pose is classified
          by its contacts after docking, and anything within 4.5 Å of residue
          {' '}{res} is catalytic. A pose qualifying as both allosteric and
          catalytic is flagged for inspection, never silently assigned.
        </p>
      </>
    )
  }
  return null
}

export default function ReceptorsStage({ stage }) {
  const [data, setData] = useState(null)
  const [entry, setEntry] = useState('6io0')
  const [visible, setVisible] = useState({})
  const [selected, setSelected] = useState(null)
  const [open, setOpen] = useState(null)

  useEffect(() => {
    fetch('/data/receptors/receptors.json')
      .then((r) => r.json())
      .then((d) => {
        setData(d)
        const v = {}
        d.regions.forEach((r) => { v[r.region] = true })
        setVisible(v)
      })
      .catch(() => setData({ entries: [], regions: [] }))
  }, [])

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
      <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>

      <div className="stats">
        {STATS.map((s) => (
          <button className="card stat" key={s.id} onClick={() => setOpen(s.id)}>
            <div className="n">{s.value(data)}</div>
            <div className="k">{s.label(data)}</div>
            <div className="stat-more">How this was built →</div>
          </button>
        ))}
      </div>

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: '3', k: 'PDB entries, fetched and hashed' },
        { n: '1', k: 'carrying R132C, the target variant' },
        { n: '2', k: 'carrying R132H, used as proxies' },
        { n: 'pH 7.1', k: 'cartilage matrix, PROPKA' },
      ]} />
      <p className="note">
        Waters are discarded and buffers stripped; the NADPH cofactor is kept,
        because it occupies real volume next to the site. Each region is the
        largest box on its centre, in any orientation, that keeps residue 132
        outside.
      </p>

      <Band hint="twelve regions built, then narrowed">Analysis</Band>

      <Verdict label="Conclusion · how many regions the screen actually uses"
        figures={[
          { n: `${data.regions.length}`, k: 'regions built and measured' },
          { n: '3', k: 'regions screened' },
          { n: '1', k: 'sub-pocket per structure' },
        ]}>
        <p>
          <strong>Twelve regions were built; three are screened, one per
            structure.</strong> Within a dimer the two copies of the pocket
          differ by less than redocking can resolve, so A and B ask the same
          question and only one is needed. Across structures they differ by
          more than it, so all three structures are kept.
        </p>
        <p>
          The merged region M was built and tested rather than assumed away,
          and rejected: it reproduced box A for 3 of 20 library compounds
          against a threshold of 80% fixed beforehand. The evidence for both
          decisions is under <strong>Validation → Region design</strong>.
        </p>
      </Verdict>

      <Verdict kind="limit" label="What this leaves uncovered">
        <p>
          The axis site is sampled in <strong>one receptor conformation
            only</strong>, and that conformation carries R132H rather than the
          R132C this work targets. Its transplanted counterparts were
          unusable: the transplanted centre put residue 132 nearer, the box
          rule shrank accordingly, and the resulting regions excluded 15% and
          32% of the library before any docking. A region that excludes a
          third of the library is a sieve, not a search region.
        </p>
      </Verdict>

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

          {regions.map((r) => (
            <div className="card" key={r.region}>
              <div className="k-head">
                <i style={{
                  display: 'inline-block', width: 10, height: 10, borderRadius: 2,
                  background: BOX_COLOUR[r.region], marginRight: 7,
                }} />
                Region {r.region}
              </div>
              <div className="props" style={{ marginTop: 8 }}>
                <div className="prop">
                  <div className="k">{r.cubic ? 'Side' : 'Sides'}</div>
                  <div className="v">
                    {r.cubic
                      ? `${r.side} Å`
                      : r.sides.map((v) => v.toFixed(1)).join(' × ') + ' Å'}
                  </div>
                </div>
                <div className="prop"><div className="k">Spin</div><div className="v">{r.spin}°</div></div>
                <div className="prop">
                  <div className="k">Headroom</div>
                  <div className="v">{r.contents.headroom != null ? `${r.contents.headroom} Å` : '—'}</div>
                </div>
                <div className="prop"><div className="k">Residue 132</div><div className="v">{r.contents.residue132} inside</div></div>
              </div>
              <table style={{ marginTop: 10 }}>
                <tbody>
                  <tr><td>Own ligand atoms</td><td className="num">{r.contents.ownLigand}</td></tr>
                  <tr><td>Other copy</td><td className="num">{r.contents.otherCopy}</td></tr>
                  <tr><td>NADPH</td><td className="num">{r.contents.nadph}</td></tr>
                  <tr><td>Waters</td><td className="num">{r.contents.waters}</td></tr>
                  <tr><td>Protein residues</td><td className="num">{r.contents.proteinResidues}</td></tr>
                </tbody>
              </table>
              <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                {r.region === 'M' ? (
                  <>
                    <strong>Union of A, B and X.</strong>{' '}
                    The smallest axis-aligned box containing all three, so it
                    is not sized by the exclusion rule and has no limiting
                    atom. It encloses residue {data.excludedResidue} by
                    necessity: A and B each touch that residue on a face and
                    lie on opposite sides of it, so any region covering both
                    contains it.
                  </>
                ) : (
                  <>
                    <strong>
                      {r.provenance === 'native'
                        ? 'Native centre'
                        : `Transplanted from ${r.source}, carrying `
                          + `${r.rmsdCarried} Å of superposition error`}
                      .
                    </strong>{' '}
                    Limited by {r.limitingAtom} at {r.limitingDistance} Å. The
                    side is twice that distance, which is the largest cube on
                    this centre that keeps residue {data.excludedResidue} out
                    in any orientation.
                  </>
                )}
              </p>
              <Verdict
                kind={isScreened(entry, r.region) ? undefined : 'limit'}
                label={isScreened(entry, r.region)
                  ? 'This region is screened'
                  : 'This region is not screened'}>
                <p>
                  {isScreened(entry, r.region) ? (
                    <>
                      <strong>One of the three regions the screen actually
                        runs in.</strong> Every library compound is docked
                      here.
                    </>
                  ) : r.region === 'M' ? (
                    <>
                      <strong>Built and tested, then rejected.</strong> It
                      reproduced box A for 3 of 20 library compounds against a
                      threshold of 80% fixed before the numbers existed. Kept
                      here because the test is part of the result.
                    </>
                  ) : r.region === 'X' ? (
                    <>
                      <strong>Built, measured, and unusable here.</strong>{' '}
                      This structure&rsquo;s axis centre is transplanted
                      rather than native, which puts residue{' '}
                      {data.excludedResidue} nearer, so the exclusion rule
                      shrinks the box until it excludes a large part of the
                      library before any docking. The axis site is screened in
                      8T7O, where the centre is native.
                    </>
                  ) : screened.size && regions.some(
                      (o) => o.region !== r.region && isScreened(entry, o.region)) ? (
                    <>
                      <strong>Built, measured, and not used.</strong> Another
                      region of this structure is screened instead: one
                      sub-pocket per structure, because within a dimer the two
                      copies differ by less than redocking can resolve, so
                      docking both would ask the same question twice.
                    </>
                  ) : (
                    <>
                      <strong>Built and measured, not screened.</strong> This
                      structure contributes a different site to the screen.
                    </>
                  )}
                </p>
              </Verdict>
            </div>
          ))}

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
        </div>
      </div>
    </>
  )
}
