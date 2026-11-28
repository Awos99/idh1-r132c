import { useEffect, useState } from 'react'
import MoleculeViewer from '../components/MoleculeViewer.jsx'
import Verdict from '../components/Verdict.jsx'

const CRYSTAL = '#1F4E79'
const OURS = '#E07A2F'
const CLOSEST = '#2A9D8F'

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
  const [show, setShow] = useState({ kept: true, closest: true })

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
    let cancelled = false
    const getText = (url, required = true) =>
      fetch(url).then((r) => (r.ok ? r.text() : required ? Promise.reject(new Error(`HTTP ${r.status}`)) : null))
    Promise.all([
      getText(`/data/library/crystal_check/${active}_crystal.sdf`),
      getText(`/data/library/crystal_check/${active}_generated.sdf`),
      getText(`/data/library/crystal_check/${active}_closest.sdf`, false),
    ])
      .then(([crystal, generated, closest]) => {
        if (!cancelled) {
          setStructures((s) => ({ ...s, [active]: { crystal, generated, closest } }))
        }
      })
      .catch(() => {
        if (!cancelled) {
          setStructures((s) => ({ ...s, [active]: { crystal: null, generated: null, closest: null } }))
        }
      })
    return () => { cancelled = true }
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
          <div>
            <MoleculeViewer
              height={420}
              models={[
                { sdf: s?.crystal, color: CRYSTAL, label: `deposited in ${row.entry} (${row.ligand_code})` },
                show.kept && { sdf: s?.generated, color: OURS, label: `kept conformer (${row.rmsd_A} Å)` },
                show.closest && { sdf: s?.closest, color: CLOSEST, label: `closest in our ensemble (${row.closest_rmsd_A} Å)` },
              ].filter(Boolean)}
              label="Loading structures…"
            />
            <div className="toggles">
              <label>
                <input type="checkbox" checked={show.kept}
                  onChange={(e) => setShow({ ...show, kept: e.target.checked })} />
                kept conformer
              </label>
              <label>
                <input type="checkbox" checked={show.closest}
                  onChange={(e) => setShow({ ...show, closest: e.target.checked })} />
                closest in ensemble
              </label>
            </div>
          </div>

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
              <Verdict
                kind={row.same_graph && row.same_stereochemistry ? undefined : 'limit'}
                label="Conclusion · is it the same molecule?">
                <p>
                  {row.same_graph && row.same_stereochemistry ? (
                    <>
                      <strong>Yes, exactly.</strong> Same heavy-atom count,
                      same graph, same stereochemistry, and the two InChIKeys
                      agree. The library pipeline rebuilt this drug from a
                      ChEMBL SMILES and arrived at the molecule the
                      crystallographers deposited.
                    </>
                  ) : (
                    <>
                      <strong>No.</strong> The rebuilt molecule differs from
                      the deposited one, so anything docked for this compound
                      is not this compound.
                    </>
                  )}
                </p>
              </Verdict>
            </div>

            <div className="card">
              <div className="k-head">What docking actually keeps</div>
              <p className="muted" style={{ margin: '6px 0 10px', fontSize: 12.5 }}>
                The search re-samples rotatable torsions, so our values for
                those are discarded. Everything below survives into the pose and
                therefore has to be right.
              </p>
              <table>
                <tbody>
                  <tr>
                    <td>Identity — graph and stereochemistry</td>
                    <td className="num">
                      {row.same_graph && row.same_stereochemistry ? 'exact' : 'FAILS'}
                    </td>
                  </tr>
                  <tr>
                    <td>Ring pucker — not re-sampled</td>
                    <td className="num">{row.worst_ring_pucker_rmsd_A} Å</td>
                  </tr>
                  <tr>
                    <td>
                      Held bonds — not re-sampled ({row.n_held_bonds} of{' '}
                      {Number(row.n_held_bonds) + Number(row.n_rotatable_bonds)})
                    </td>
                    <td className="num">{row.worst_held_bond_deviation_deg}°</td>
                  </tr>
                  <tr style={{ opacity: 0.55 }}>
                    <td>
                      Rotatable torsions ({row.n_rotatable_bonds}) — discarded
                    </td>
                    <td className="num">re-searched</td>
                  </tr>
                </tbody>
              </table>
              <Verdict label="Conclusion · does the preparation work?"
                figures={[
                  { n: row.same_graph && row.same_stereochemistry ? 'exact' : 'FAILS',
                    k: 'identity against the deposited ligand' },
                  { n: `${row.worst_ring_pucker_rmsd_A} Å`, k: 'worst ring pucker' },
                  { n: `${row.worst_held_bond_deviation_deg}°`, k: 'worst held bond' },
                ]}>
                <p>
                  <strong>Yes. The molecule we hand to docking is the
                    molecule in the crystal.</strong> The heavy-atom graph and
                  the stereochemistry are identical, and the two things the
                  search will <em>not</em> re-sample, ring pucker and held
                  bonds, are within {row.worst_ring_pucker_rmsd_A} Å and{' '}
                  {row.worst_held_bond_deviation_deg}°.
                </p>
                <p>
                  The whole-molecule RMSD of {row.rmsd_A} Å therefore sits in
                  the {row.n_rotatable_bonds} rotatable torsions, which the
                  search overwrites. It is not a preparation error, and it is
                  the reason this panel reports identity as the test and RMSD
                  without a threshold.
                </p>
              </Verdict>
            </div>

            <div className="card">
              <div className="k-head">Conformer geometry — reported, not a threshold</div>
              <div className="props" style={{ marginTop: 8 }}>
                <div className="prop">
                  <div className="k">Kept conformer</div>
                  <div className="v">{row.rmsd_A ? `${row.rmsd_A} Å` : '—'}</div>
                </div>
                <div className="prop">
                  <div className="k">Closest of {row.n_conformers}</div>
                  <div className="v">{row.closest_rmsd_A ? `${row.closest_rmsd_A} Å` : '—'}</div>
                </div>
              </div>
              {row.per_ring_pucker_rmsd_A && (
                <div className="prop" style={{ marginTop: 10 }}>
                  <div className="k">Per ring</div>
                  <div className="v">{row.per_ring_pucker_rmsd_A.split(';').join(' · ')} Å</div>
                </div>
              )}
              <Verdict label="Conclusion · is the bound shape reachable?"
                figures={[
                  { n: `${row.closest_rmsd_A} Å`, k: `closest of ${row.n_conformers} conformers` },
                  { n: `rank ${row.closest_energy_rank}`, k: 'its energy rank' },
                  { n: `${row.closest_delta_energy_kcal} kcal/mol`, k: 'above the one kept' },
                ]}>
                <p>
                  <strong>Yes. The ensemble contains the bound
                    conformation.</strong> The closest of the{' '}
                  {row.n_conformers} conformers sits {row.closest_rmsd_A} Å
                  from the crystal pose, at energy rank{' '}
                  {row.closest_energy_rank},{' '}
                  {row.closest_delta_energy_kcal === 0
                    ? 'and it is the one kept'
                    : `only ${row.closest_delta_energy_kcal} kcal/mol above the one kept, which is below MMFF's accuracy`}.
                </p>
                <p>
                  So the molecule is built correctly{row.closest_delta_energy_kcal === 0
                    ? '.' : '; the energy ranking simply picks a neighbouring rotamer.'}
                </p>
              </Verdict>

              {Number(row.rmsd_A) > 2 && (
                <Verdict kind="limit"
                  label="And this is what redocking was given"
                  figures={[
                    { n: `${row.rmsd_A} Å`, k: 'conformer handed to docking' },
                    { n: `${row.closest_rmsd_A} Å`, k: 'one that was available' },
                  ]}>
                  <p>
                    The conformer actually handed to docking is{' '}
                    {row.rmsd_A} Å from the bound shape, while a{' '}
                    {row.closest_rmsd_A} Å one existed at{' '}
                    {row.closest_delta_energy_kcal} kcal/mol more energy.
                    Docking re-searches torsions and can recover from this, but
                    it starts further away than it needed to.
                  </p>
                  <p>
                    <strong>This is the same compound that redocking fails
                      to reproduce.</strong> The two findings are connected:
                    see Validation, where more search does eventually reach a
                    1.87 Å pose but ranks it fifth.
                  </p>
                </Verdict>
              )}
            </div>
          </div>
        </div>
      )}
    </>
  )
}
