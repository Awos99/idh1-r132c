import { useEffect, useRef, useState } from 'react'
import * as $3Dmol from '3dmol'

const CHAIN_A = '#7E8CA0'
const CHAIN_B = '#C9A978'
const LIGAND = '#E07A2F'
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
function StructureView({ entry, regions, markers, visible }) {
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
        v.addStyle({ hetflag: true, not: { resn: ['HOH'] } },
          { stick: { radius: 0.16, color: LIGAND } })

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
  }, [entry, JSON.stringify(visible), regions.length])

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
            onClick={() => setEntry(e.id)}>
            {e.id.toUpperCase()} · {e.variant}
          </button>
        ))}
      </div>

      <div className="browser" style={{ gridTemplateColumns: '1fr 340px' }}>
        <div>
          <StructureView entry={entry} regions={regions}
            markers={data.markers?.[entry]} visible={visible} />
          <div className="legend">
            <span><i style={{ background: CHAIN_A }} />chain A</span>
            <span><i style={{ background: CHAIN_B }} />chain B</span>
            <span><i style={{ background: LIGAND }} />ligands and cofactor</span>
            <span><i style={{ background: RES132 }} />residue {data.excludedResidue}</span>
          </div>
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
                <strong>
                  {r.provenance === 'native'
                    ? 'Native centre'
                    : `Transplanted from ${r.source}, carrying ${r.rmsdCarried} Å of superposition error`}
                  .
                </strong>{' '}
                Limited by {r.limitingAtom} at {r.limitingDistance} Å. The side is
                twice that distance, which is the largest cube on this centre
                that keeps residue {data.excludedResidue} out in any orientation.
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
