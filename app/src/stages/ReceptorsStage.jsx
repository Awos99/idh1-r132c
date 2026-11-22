import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'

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

export default function ReceptorsStage({ stage }) {
  const [data, setData] = useState(null)
  const [entry, setEntry] = useState('6io0')
  const [visible, setVisible] = useState({})
  const [selected, setSelected] = useState(null)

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
  const info = data.entries.find((e) => e.id === entry)

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>

      <div className="stats">
        <div className="card stat">
          <div className="n">{data.entries.length}</div>
          <div className="k">structures prepared</div>
        </div>
        <div className="card stat">
          <div className="n">{data.regions.length} / 12</div>
          <div className="k">search regions built</div>
        </div>
        <div className="card stat">
          <div className="n">
            {data.regions.filter((r) => r.provenance === 'transplanted').length}
          </div>
          <div className="k">centres transplanted by superposition</div>
        </div>
        <div className="card stat">
          <div className="n">
            {data.regions.filter((r) => r.region !== 'M'
              && r.contents.residue132 > 0).length}
          </div>
          <div className="k">
            site regions containing residue {data.excludedResidue}
          </div>
        </div>
      </div>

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
              <p className="note" style={{ marginBottom: 0, marginTop: 10 }}>
                The pocket superposes <em>worse</em> than the protein containing
                it, in both cases. That is the holo bias as a measurement rather
                than a caveat, and the reason one receptor conformation cannot
                represent this site. Greyed rows are the chain mapping not used.
              </p>
            </div>
          )}
        </div>
      </div>
    </>
  )
}
