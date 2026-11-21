import { useEffect, useMemo, useState } from 'react'
import MoleculeViewer from '../components/MoleculeViewer.jsx'
import CrystalCheck from './CrystalCheck.jsx'

const MAX_ROWS = 400

function Stat({ n, k }) {
  return (
    <div className="card stat">
      <div className="n">{typeof n === 'number' ? n.toLocaleString() : n}</div>
      <div className="k">{k}</div>
    </div>
  )
}

function Browser({ index }) {
  const [query, setQuery] = useState('')
  const [selected, setSelected] = useState(null)
  const [sdf, setSdf] = useState(null)
  const [loading, setLoading] = useState(false)

  const hits = useMemo(() => {
    const q = query.trim().toLowerCase()
    if (!q) return index
    return index.filter(
      (d) =>
        d.name.toLowerCase().includes(q) ||
        d.parent.toLowerCase().includes(q) ||
        d.inchikey.toLowerCase().startsWith(q)
    )
  }, [index, query])

  useEffect(() => {
    if (!selected) return
    let cancelled = false
    setLoading(true)
    setSdf(null)
    fetch(`/data/library/sdf/${selected.id}.sdf`)
      .then((r) => (r.ok ? r.text() : null))
      .then((t) => !cancelled && setSdf(t))
      .catch(() => !cancelled && setSdf(null))
      .finally(() => !cancelled && setLoading(false))
    return () => {
      cancelled = true
    }
  }, [selected])

  return (
    <div className="browser">
      <div>
        <input
          className="search"
          placeholder="Search name, ChEMBL id or InChIKey"
          value={query}
          onChange={(e) => setQuery(e.target.value)}
        />
        <div className="hits">
          {hits.length.toLocaleString()} of {index.length.toLocaleString()} records
          {hits.length > MAX_ROWS && ` · showing first ${MAX_ROWS}`}
        </div>
        <div className="list">
          {hits.slice(0, MAX_ROWS).map((d) => (
            <button
              key={d.id}
              className={`row ${selected?.id === d.id ? 'selected' : ''}`}
              onClick={() => setSelected(d)}
            >
              <div className="rname">{d.name}</div>
              <div className="rmeta">
                {d.parent} · {d.heavy} heavy
                {d.refCharge !== null && d.refCharge !== undefined &&
                  ` · charge ${d.refCharge > 0 ? '+' : ''}${d.refCharge}`}
                {(d.pIndex > 0 || d.sIndex > 0) && ` · state p${d.pIndex}/s${d.sIndex}`}
              </div>
            </button>
          ))}
          {hits.length === 0 && (
            <div style={{ padding: 14 }} className="muted">
              Nothing matches.
            </div>
          )}
        </div>
      </div>

      <div className="detail">
        <MoleculeViewer
          models={[{ sdf, color: '#1F4E79', label: 'prepared conformer' }]}
          label={
            loading
              ? 'Loading structure…'
              : selected && !sdf
                ? 'No 3D structure: this record failed conformer embedding.'
                : undefined
          }
        />
        {selected && (
          <div className="card">
            <h2 style={{ margin: '0 0 2px', fontSize: 16 }}>{selected.name}</h2>
            <div className="muted mono" style={{ marginBottom: 12 }}>
              {selected.id}
            </div>

            <div style={{ marginBottom: 12 }}>
              {selected.compartmentSensitive && (
                <span className="tag warn">pKa near 7, charge uncertain</span>
              )}
              {selected.refCharge !== selected.charge && (
                <span className="tag">docking state differs from reported charge</span>
              )}
              {selected.pIndex > 0 && <span className="tag">protonation state {selected.pIndex + 1}</span>}
              {selected.unassigned > 0 && (
                <span className="tag">{selected.unassigned} unassigned stereocentre{selected.unassigned > 1 ? 's' : ''}</span>
              )}
              {selected.beyondCap && <span className="tag warn">beyond the stereo cap</span>}
              {!selected.has3d && <span className="tag warn">no 3D structure</span>}
            </div>

            <div className="props">
              <div className="prop"><div className="k">Heavy atoms</div><div className="v">{selected.heavy}</div></div>
              <div className="prop"><div className="k">Mol. weight</div><div className="v">{selected.mw.toFixed(1)}</div></div>
              <div className="prop">
                <div className="k">Reported charge</div>
                <div className="v">{selected.refCharge > 0 ? `+${selected.refCharge}` : selected.refCharge}</div>
              </div>
              <div className="prop">
                <div className="k">This docking state</div>
                <div className="v">{selected.charge > 0 ? `+${selected.charge}` : selected.charge}</div>
              </div>
              <div className="prop">
                <div className="k">Longest dim.</div>
                <div className="v">{selected.longest ? `${selected.longest.toFixed(2)} Å` : '—'}</div>
              </div>
            </div>

            <div style={{ marginTop: 14 }}>
              <div className="prop"><div className="k">InChIKey</div><div className="v">{selected.inchikey}</div></div>
            </div>
            <div style={{ marginTop: 10 }}>
              <div className="prop"><div className="k">SMILES</div></div>
              <div className="smiles">{selected.smiles}</div>
            </div>

            {selected.mergedIds.length > 0 && (
              <p className="note" style={{ marginBottom: 0 }}>
                Salt and alternative entries merged into this one:{' '}
                <span className="mono">{selected.mergedIds.join(', ')}</span>. They
                reduce to the same structure once counter-ions are stripped.
              </p>
            )}
          </div>
        )}
      </div>
    </div>
  )
}

function Attrition({ summary }) {
  return (
    <div style={{ display: 'grid', gap: 18, gridTemplateColumns: 'repeat(auto-fit, minmax(300px, 1fr))' }}>
      <div className="card">
        <h2 style={{ margin: '0 0 10px', fontSize: 15 }}>What survives each step</h2>
        <table>
          <thead>
            <tr><th>Step</th><th className="num">Remaining</th></tr>
          </thead>
          <tbody>
            {summary.attrition.map((a) => (
              <tr key={a.step}>
                <td>{a.step}</td>
                <td className="num">{a.remaining.toLocaleString()}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <p className="note" style={{ marginBottom: 0 }}>
          The only exclusions are structural: things that are not a single
          discrete organic molecule and so cannot be docked. No drug-likeness,
          size, Lipinski or PAINS filter is applied, because filtering on the
          descriptors that drove oncology development would reintroduce the bias
          this work exists to escape.
        </p>
      </div>

      <div className="card">
        <h2 style={{ margin: '0 0 10px', fontSize: 15 }}>Where compounds went, and what changed</h2>
        <table>
          <thead>
            <tr><th>Reason</th><th className="num">Count</th></tr>
          </thead>
          <tbody>
            {summary.detail.map((d) => (
              <tr key={d.reason}>
                <td>{d.reason}</td>
                <td className="num">{d.count.toLocaleString()}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      {summary.failures.length > 0 && (
        <div className="card">
          <h2 style={{ margin: '0 0 10px', fontSize: 15 }}>
            Embedding failures ({summary.failures.length})
          </h2>
          <p className="muted" style={{ marginTop: 0 }}>
            Named rather than dropped silently. They are not a random sample, so
            a shortened denominator would bias the size statistics.
          </p>
          <table>
            <thead><tr><th>Record</th><th>Name</th></tr></thead>
            <tbody>
              {summary.failures.slice(0, 80).map((f) => (
                <tr key={f.id}>
                  <td className="mono">{f.id}</td>
                  <td>{f.name}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
    </div>
  )
}

export default function LibraryStage({ stage }) {
  const [index, setIndex] = useState(null)
  const [summary, setSummary] = useState(null)
  const [tab, setTab] = useState('browse')

  useEffect(() => {
    Promise.all([
      fetch('/data/library/index.json').then((r) => r.json()),
      fetch('/data/library/summary.json').then((r) => r.json()),
    ])
      .then(([i, s]) => {
        setIndex(i)
        setSummary(s)
      })
      .catch(() => setIndex([]))
  }, [])

  if (!index) return <p className="muted">Loading library…</p>

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">
        {stage.subtitle} · Chapter {stage.chapter}
      </p>

      {summary && (
        <div className="stats">
          <Stat n={summary.substances} k="distinct approved substances" />
          <Stat n={summary.records} k="library records (states × isomers)" />
          <Stat n={summary.with3d} k="with a 3D conformer" />
          <Stat n={summary.embeddingFailures} k="embedding failures" />
        </div>
      )}

      <div className="tabs">
        <button className={`tab ${tab === 'browse' ? 'active' : ''}`} onClick={() => setTab('browse')}>
          Browse
        </button>
        <button className={`tab ${tab === 'attrition' ? 'active' : ''}`} onClick={() => setTab('attrition')}>
          Attrition
        </button>
        <button className={`tab ${tab === 'crystal' ? 'active' : ''}`} onClick={() => setTab('crystal')}>
          Crystal check
        </button>
      </div>

      {tab === 'browse' && <Browser index={index} />}
      {tab === 'attrition' && summary && <Attrition summary={summary} />}
      {tab === 'crystal' && <CrystalCheck />}
    </>
  )
}
