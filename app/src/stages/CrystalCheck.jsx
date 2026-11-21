import { useEffect, useState } from 'react'
import MoleculeViewer from '../components/MoleculeViewer.jsx'

const CRYSTAL = '#1F4E79'
const OURS = '#E07A2F'

/**
 * The two approved drugs that also sit in crystal structures we use.
 *
 * Two comparisons are shown and they are not the same kind of thing. Identity
 * is a pass/fail test of the library pipeline. RMSD is reported without a
 * threshold, because a gas-phase minimised conformer is not expected to
 * reproduce a bound pose and the methods chapter does not ask it to.
 */
export default function CrystalCheck() {
  const [rows, setRows] = useState(null)
  const [structures, setStructures] = useState({})
  const [active, setActive] = useState(null)

  useEffect(() => {
    fetch('/data/library/crystal_check/crystal_check.json')
      .then((r) => (r.ok ? r.json() : []))
      .then((d) => {
        setRows(d)
        if (d.length) setActive(d[0].drug)
      })
      .catch(() => setRows([]))
  }, [])

  useEffect(() => {
    if (!active || structures[active]) return
    Promise.all([
      fetch(`/data/library/crystal_check/${active}_crystal.sdf`).then((r) => r.text()),
      fetch(`/data/library/crystal_check/${active}_generated.sdf`).then((r) => r.text()),
    ]).then(([crystal, generated]) =>
      setStructures((s) => ({ ...s, [active]: { crystal, generated } }))
    )
  }, [active])

  if (!rows) return <p className="muted">Loading…</p>
  if (!rows.length)
    return (
      <div className="card">
        <p className="muted" style={{ margin: 0 }}>
          Not run yet. Run <span className="mono">06_crystal_check.py</span>.
        </p>
      </div>
    )

  const row = rows.find((r) => r.drug === active)
  const s = structures[active]

  return (
    <>
      <p className="note" style={{ marginTop: 0 }}>
        Two of the approved drugs in this library are also bound in crystal
        structures used as receptors. They are the only compounds where a
        measured answer exists to check our preparation against.
      </p>

      <div className="tabs" style={{ marginBottom: 14 }}>
        {rows.map((r) => (
          <button
            key={r.drug}
            className={`tab ${r.drug === active ? 'active' : ''}`}
            onClick={() => setActive(r.drug)}
          >
            {r.drug} · {r.entry}
          </button>
        ))}
      </div>

      {row && (
        <div className="browser" style={{ gridTemplateColumns: '1fr 340px' }}>
          <MoleculeViewer
            height={420}
            models={[
              { sdf: s?.crystal, color: CRYSTAL, label: `deposited in ${row.entry} (${row.ligand_code})` },
              { sdf: s?.generated, color: OURS, label: 'our prepared conformer' },
            ]}
            label="Loading structures…"
          />

          <div style={{ display: 'grid', gap: 14 }}>
            <div className="card">
              <div className="k-head">Identity — this is the test</div>
              <table style={{ marginTop: 6 }}>
                <tbody>
                  <tr>
                    <td>Heavy atoms</td>
                    <td className="num">
                      {row.deposited_heavy_atoms} vs {row.our_heavy_atoms}
                    </td>
                  </tr>
                  <tr>
                    <td>Same heavy-atom graph</td>
                    <td className="num">{row.same_graph ? 'yes' : 'NO'}</td>
                  </tr>
                  <tr>
                    <td>Same stereochemistry</td>
                    <td className="num">{row.same_stereochemistry ? 'yes' : 'NO'}</td>
                  </tr>
                </tbody>
              </table>
              <div className="prop" style={{ marginTop: 10 }}>
                <div className="k">InChIKey, deposited</div>
                <div className="v">{row.deposited_inchikey}</div>
              </div>
              <div className="prop" style={{ marginTop: 6 }}>
                <div className="k">InChIKey, ours</div>
                <div className="v">{row.our_inchikey}</div>
              </div>
            </div>

            <div className="card">
              <div className="k-head">Geometry — reported, not a threshold</div>
              <div className="props" style={{ marginTop: 8 }}>
                <div className="prop">
                  <div className="k">Heavy-atom RMSD</div>
                  <div className="v">{row.rmsd_A ? `${row.rmsd_A} Å` : '—'}</div>
                </div>
                <div className="prop">
                  <div className="k">Ring RMSD</div>
                  <div className="v">{row.ring_rmsd_A ? `${row.ring_rmsd_A} Å` : '—'}</div>
                </div>
              </div>
              <p className="note" style={{ marginBottom: 0, marginTop: 12 }}>
                Our conformer is an MMFF-minimised gas-phase geometry; the
                crystal one is the bound conformation. A difference is expected,
                and docking re-samples every acyclic torsion anyway. The{' '}
                <strong>ring</strong> RMSD is the one that bears on a real
                limitation, because ring puckers are <em>not</em> re-sampled: a
                compound enters the screen with the rings it was built with.
              </p>
            </div>
          </div>
        </div>
      )}
    </>
  )
}
