import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'
import { useEffect, useMemo, useState } from 'react'
import MoleculeViewer from '../components/MoleculeViewer.jsx'
import CrystalCheck from './CrystalCheck.jsx'
import Modal from '../components/Modal.jsx'

const MAX_ROWS = 400

function Stat({ n, k, onOpen }) {
  const body = (
    <>
      <div className="n">{typeof n === 'number' ? n.toLocaleString() : n}</div>
      <div className="k">{k}</div>
      {onOpen && <div className="stat-more">How this was built →</div>}
    </>
  )
  return onOpen
    ? <button className="card stat" onClick={onOpen}>{body}</button>
    : <div className="card stat">{body}</div>
}

/** The long explanation behind each library headline number. */
const LIB_STATS = {
  substances: {
    title: 'Distinct approved substances',
    subtitle: 'What one substance means here, and what it does not',
  },
  records: {
    title: 'Library records',
    subtitle: 'Why there are more records than substances',
  },
  with3d: {
    title: 'The dockable library',
    subtitle: 'Records that actually have a 3D structure',
  },
  failures: {
    title: 'Embedding failures',
    subtitle: 'What failed, and why it is not a random sample',
  },
}

function LibDetail({ id, summary, facts }) {
  const ref = facts?.protonation?.reference
  const ph = facts?.protonation
  if (id === 'substances') {
    return (
      <>
        <p>
          Extracted from <strong>ChEMBL 37</strong> on{' '}
          <code>max_phase = 4</code>, which means approved for human use
          somewhere in the world. That is the whole inclusion rule. The query
          and its field list are pinned in <code>config/library.yaml</code>,
          and the downloaded extract is hash-checked on every run rather than
          refetched, so the library cannot drift under the results.
        </p>
        <h3>From 4,225 to {summary.substances.toLocaleString()}</h3>
        <p>
          The reductions are <strong>structural only</strong>. Things that are
          not a single discrete organic molecule cannot be docked: mixtures,
          antibodies and proteins, inorganics, and entries with no deposited
          structure. Salts and counter-ions are stripped to the largest
          organic fragment, which is the species that does the binding.
          Duplicates are then merged on InChIKey.
        </p>
        <p>
          <strong>No drug-likeness filter is applied.</strong> No Lipinski, no
          size cut, no PAINS. Filtering on the descriptors that drove oncology
          development would reintroduce exactly the bias this work exists to
          escape, and the compounds of interest here are approved drugs that
          were never developed for this target.
        </p>
        <p className="note">
          Three defects were found and fixed in this step, each of which
          looked reasonable until it was measured: a tautomer canonicaliser
          that silently destroyed stereochemistry; deduplication on InChIKey
          that discarded protonation states, because a zwitterion and its
          neutral form share a key; and a size threshold standing in for
          &ldquo;is this organic&rdquo;, which dropped hydroxyurea, glycine,
          cysteamine and DMSO.
        </p>
      </>
    )
  }

  if (id === 'records') {
    return (
      <>
        <p>
          One substance becomes several records because a molecule in water is
          not one fixed object. Each record is a specific{' '}
          <strong>protonation state × stereoisomer</strong> combination, and
          each is docked separately.
        </p>
        <h3>Protonation, at pH {ph?.ph ?? '…'}</h3>
        <p>
          Dimorphite-DL enumerates the ionisation states plausible at pH{' '}
          {ph?.ph ?? '…'} ± {ph?.window ?? '…'}. That value is the measured{' '}
          <strong>intracellular</strong> pH of articular chondrocytes, not the
          pH of cartilage matrix, which is lower, and not the 7.4 of blood.
          IDH1 is a cytosolic enzyme, so a drug binds it inside the cell and
          the inside of the cell is the compartment that matters.
        </p>
        {ref && (
          <div className="cite">
            <div className="ctitle">
              {ref.authors} ({ref.year}). {ref.title}
            </div>
            <div className="cmeta">
              <em>{ref.journal}</em> {ref.locator} ·{' '}
              <a href={ref.url} target="_blank" rel="noopener noreferrer">
                doi:{ref.doi}
              </a>{' '}
              · PMID {ref.pmid}
            </div>
            <div className="cmeta">{ref.measured}</div>
            {ref.caveats?.length > 0 && (
              <ul className="ccav">
                {ref.caveats.map((c) => <li key={c}>{c}</li>)}
              </ul>
            )}
          </div>
        )}
        <h3>Stereochemistry</h3>
        <p>
          Unspecified stereocentres are enumerated, capped at{' '}
          {facts?.library?.stereoCap ?? '…'} isomers per record. Compounds
          with more stereocentres than the cap are flagged rather than
          dropped, because silently taking a few of many would misrepresent
          what was screened. <strong>They are listed below</strong>, and in{' '}
          <code>results/tables/library_stereo_capped.csv</code>.
        </p>
        {summary.stereoCapped?.length > 0 && (
          <details className="listing">
            <summary>
              {summary.stereoCapped.length} substances past the cap, screened
              on one stereoisomer each
            </summary>
            <p className="note" style={{ marginTop: 10 }}>
              The flag counts stereocentres RDKit reports as unassigned, and
              that <strong>over-reports for cage systems</strong>: the four
              bridgehead carbons of an adamantane are returned as unassigned
              centres although the cage is rigid and has one form. Amantadine,
              which has no stereochemistry at all, is in this list for that
              reason. The count is therefore an upper bound on how many
              substances are genuinely represented by one of several forms.
            </p>
            <table>
              <thead>
                <tr><th>Substance</th><th>ChEMBL</th>
                  <th className="num">Records screened</th>
                  <th className="num">Heavy atoms</th></tr>
              </thead>
              <tbody>
                {summary.stereoCapped.map((e) => (
                  <tr key={e.id}>
                    <td>{e.name}</td>
                    <td className="mono">{e.id}</td>
                    <td className="num">{e.built}</td>
                    <td className="num">{e.heavy}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </details>
        )}
        <h3>3D structures</h3>
        <p>
          Ten conformers per record by ETKDGv3, minimised with MMFF94, best
          kept, with a fixed seed so the build reproduces. A 120-second budget
          per molecule stops one pathological macrocycle from stalling the
          run.
        </p>
      </>
    )
  }

  if (id === 'with3d') {
    return (
      <>
        <p>
          <strong>
            This is the number that matters, and it is not the record count.
          </strong>{' '}
          Standardisation produced {summary.records.toLocaleString()} records,
          but {summary.embeddingFailures} of them could not be built in 3D,
          leaving <strong>{summary.with3d.toLocaleString()}</strong> that can
          actually be docked. Every count reported downstream refers to this
          figure.
        </p>
        <p>
          The gap is not a filter. Nothing was excluded by a rule or a
          threshold; the embedding simply failed on those records, and the
          attrition table now carries the step so the two numbers cannot be
          confused.
        </p>
        <h3>Does the preparation actually work?</h3>
        <p>
          Tested, not assumed. The pipeline rebuilds ivosidenib and
          olutasidenib from their names alone and compares them with the
          molecules in the deposited crystal structures. Identity matches
          exactly. Ring puckers agree to within 0.25 Å and held bonds to
          within a couple of degrees, and both of those survive into a docked
          pose because docking does not change them.
        </p>
        <p>
          The rotatable torsions differ more, and that is expected rather
          than worrying: docking re-searches every one of them, so the
          conformer&rsquo;s own torsion angles are discarded before scoring.
          What has to be right is what docking <em>keeps</em>, and that is
          what the Crystal check tab shows.
        </p>
      </>
    )
  }

  if (id === 'failures') {
    return (
      <>
        <p>
          {summary.embeddingFailures} records produced no 3D conformer, after
          a retry from random coordinates recovered some that first failed.
        </p>
        <h3>Why this is reported rather than buried</h3>
        <p>
          They are <strong>not a random sample</strong>, so they bias the
          geometry they are missing from. Every one is a bridged polycyclic
          that exceeded the per-molecule time budget rather than being
          refused: quinuclidines (quinine, quinidine, solifenacin,
          palonosetron, dolasetron, umeclidinium, aclidinium), the bridged
          morphinan buprenorphine, the ajmaline prajmalium, and maprotiline.
          Compact molecules, so they belong near the median of the size
          distribution rather than in its tail.
        </p>
        <p>
          The 95th-percentile longest dimension is nonetheless quoted as a{' '}
          <strong>floor, not an estimate</strong>, because recovering missing
          records can only move a percentile upward, and any box sized from
          it is therefore sized from a lower bound.
        </p>
        <h3>Which medicines are absent from the screen</h3>
        <p>
          A substance is only lost when <strong>every one</strong> of its
          records failed. A drug with four stereoisomers of which one fails is
          still screened, on the other three. So the{' '}
          {summary.embeddingFailures} failed records are{' '}
          <strong>not</strong> {summary.embeddingFailures} missing drugs:
          they come to{' '}
          <strong>{summary.excludedSubstances?.length ?? 0} medicines that
          cannot be ranked at all</strong>, out of{' '}
          {summary.substances.toLocaleString()}.
        </p>
        {summary.excludedSubstances?.length > 0 && (
          <table>
            <thead>
              <tr><th>Medicine</th><th>ChEMBL</th>
                <th className="num">Records</th><th className="num">Heavy</th></tr>
            </thead>
            <tbody>
              {summary.excludedSubstances.map((e) => (
                <tr key={e.id}>
                  <td>{e.name}</td>
                  <td className="num">{e.id}</td>
                  <td className="num">0 / {e.records}</td>
                  <td className="num">{e.heavy}</td>
                </tr>
              ))}
            </tbody>
          </table>
        )}
        {summary.partialSubstances?.length > 0 && (
          <>
            <h3>Built in part</h3>
            <p>
              These {summary.partialSubstances.length} are screened, but on
              fewer forms than were enumerated: some protonation state or
              stereoisomer failed to embed. They are ranked on what was built,
              so a form that might have scored better is simply not present.
              Worth knowing if one of them appears near a cut-off.
            </p>
            <table>
              <thead>
                <tr><th>Medicine</th><th className="num">Built</th></tr>
              </thead>
              <tbody>
                {summary.partialSubstances.map((e) => (
                  <tr key={e.id}>
                    <td>{e.name}</td>
                    <td className="num">{e.built} / {e.records}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </>
        )}
        {summary.failures?.length > 0 && (
          <>
            <h3>Every failed record</h3>
            <table>
              <thead>
                <tr><th>Compound</th><th>Reason</th></tr>
              </thead>
              <tbody>
                {summary.failures.slice(0, 40).map((f) => (
                  <tr key={f.id}>
                    <td>{f.name || f.id}</td>
                    <td className="num">{f.reason}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </>
        )}
      </>
    )
  }
  return null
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

function Attrition({ summary, facts }) {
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
              <tr key={a.step} style={a.final ? { fontWeight: 600 } : undefined}>
                <td style={a.final ? { borderTop: '2px solid var(--rule-strong)' }
                  : undefined}>{a.step}</td>
                <td className="num"
                  style={a.final ? { borderTop: '2px solid var(--rule-strong)' }
                    : undefined}>
                  {a.remaining.toLocaleString()}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
        <Verdict label="Conclusion · what is actually screened"
          figures={[
            { n: summary.with3d.toLocaleString(), k: 'records entering the screen' },
            { n: summary.substances.toLocaleString(), k: 'distinct substances' },
            { n: String(summary.excludedSubstances?.length ?? 0),
              k: 'substances with no 3D structure at all' },
          ]}>
          <p>
            <strong>{summary.with3d.toLocaleString()} records is the library
              the screen runs on</strong>, not the{' '}
            {summary.records.toLocaleString()} that standardisation ends with.
            The {summary.embeddingFailures} between them produced no 3D
            conformer and cannot be docked. Every later count refers to the
            smaller figure.
          </p>
          <p>
            The difference is <strong>not a filter</strong>: nothing was
            excluded by a rule, the embedding simply failed. The only rule-based
            exclusions in the whole table are structural, things that are not a
            single discrete organic molecule. No drug-likeness, size, Lipinski
            or PAINS filter is applied, because filtering on the descriptors
            that drove oncology development would reintroduce the bias this
            work exists to escape.
          </p>
        </Verdict>
        <Verdict kind="limit" label="What the missing records do to the numbers">
          <p>
            Those {summary.embeddingFailures} are <em>not</em> a random
            sample, so they bias the geometry they are missing from. They
            divide into large macrocycles, which belong in the tail of the
            size distribution, and compact bridged polycyclics, which belong
            near the median.
          </p>
          <p>
            The missing tail is why the 95th-percentile longest dimension is
            quoted as a <strong>floor rather than an estimate</strong>:
            recovering these records can only move it upward, so every box
            sized against it is sized against a lower bound.
          </p>
        </Verdict>


        <h3 style={{ fontSize: 13, textTransform: 'uppercase',
          letterSpacing: '0.04em', color: 'var(--ink-faint)',
          margin: '20px 0 8px' }}>
          Medicines absent from the screen
        </h3>
        <p className="note">
          {summary.excludedSubstances?.length ?? 0} of{' '}
          {summary.substances.toLocaleString()} substances have no 3D
          structure at all and cannot be ranked. Not the same as the{' '}
          {summary.embeddingFailures} failed records: a substance survives if
          any one of its forms was built.
        </p>
        <table>
          <tbody>
            {(summary.excludedSubstances || []).map((e) => (
              <tr key={e.id}>
                <td>{e.name}</td>
                <td className="num">{e.id}</td>
                <td className="num">0 / {e.records} forms</td>
              </tr>
            ))}
          </tbody>
        </table>
        <Verdict label="Conclusion · a recoverable gap, not a structural one"
          figures={[
            { n: String(summary.excludedSubstances?.length ?? 0),
              k: 'substances absent from the screen' },
            { n: '0', k: 'refused by a rule' },
          ]}>
          <p>
          Every one of them <strong>ran out of time rather than
          failing</strong>: the embedding was abandoned at the per-molecule
          budget, not refused. They are bridged polycyclics, which
          distance-geometry embeds slowly because the ring-closure
          constraints are heavily coupled, and the budget exists so one such
          molecule cannot stall the whole build. This is therefore a
          recoverable gap rather than a structural one, and{' '}
          <code>03_conformers.py --retry-failed --timeout N</code> rebuilds
          exactly these records and merges them in. Listed by name here and
          in{' '}
          <code>results/tables/library_excluded_substances.csv</code>, so the
          screen can state what it did not cover.
          {summary.partialSubstances?.length > 0 && (
            <> A further {summary.partialSubstances.length} are screened on
            fewer forms than were enumerated; open the card above for those.</>
          )}
          </p>
        </Verdict>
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
        <Verdict label="Conclusion · what this table is, and is not">
          <p>
            These are <strong>reasons, not filters</strong>. Most rows record
            a change made to a record (a salt stripped, a tautomer
            canonicalised, a protonation state added), not a record removed.
            Only the rows naming a structural disqualification take anything
            out of the library.
          </p>
          <p>
            Counts here therefore do not sum to the attrition above, and are
            not meant to: a single compound can appear in several rows.
          </p>
        </Verdict>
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

export default function LibraryStage({ stage, onOpen, ready, facts }) {
  const [index, setIndex] = useState(null)
  const [summary, setSummary] = useState(null)
  const [tab, setTab] = useState('browse')
  const [open, setOpen] = useState(null)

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

      {open && summary && (
        <Modal title={LIB_STATS[open].title} subtitle={LIB_STATS[open].subtitle}
          onClose={() => setOpen(null)}>
          <LibDetail id={open} summary={summary} facts={facts} />
        </Modal>
      )}

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: '4,225', k: 'ChEMBL records at max_phase 4' },
        { n: 'approved', k: 'somewhere in the world, not only EU or US' },
        { n: 'pH 7.1', k: 'protonation states enumerated' },
        { n: 'no filter', k: 'on size, Lipinski or drug-likeness' },
      ]}>
      <p>
        Deliberately unfiltered on the descriptors that drove oncology
        development: filtering on them would reintroduce the bias this work
        exists to escape. The only exclusions are structural, things that are
        not a single discrete organic molecule and so cannot be docked.
      </p>
      </Inputs>

      <Band hint="standardised, then built in 3D">Analysis</Band>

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

      {summary && (
        <StepConclusion
          headline={`${summary.with3d.toLocaleString()} drug records are ready to dock, covering ${summary.substances.toLocaleString()} distinct substances.`}
          figures={[
            { n: summary.with3d.toLocaleString(), k: 'dockable records',
              open: 'with3d' },
            { n: summary.records.toLocaleString(),
              k: 'library records (states × isomers)', open: 'records' },
            { n: summary.substances.toLocaleString(),
              k: 'distinct substances', open: 'substances' },
            { n: String(summary.embeddingFailures),
              k: 'embedding failures', open: 'failures' },
          ]}
          onFigure={setOpen}
          next={{ step: '03', slug: 'regions', title: 'Which regions',
                  ready: ready?.has('regions') }}
          onOpen={onOpen}>
          <p>
            Nothing was filtered on size or drug-likeness, so the library is
            not pre-shaped by the assumptions it is meant to test. The only
            exclusions are structural.
          </p>
          <p>
            A sample of this library is what the next step uses to decide how
            many search regions are really needed.
          </p>
          {facts?.placement && (
            <p>
              <strong>One filter is applied, and not here.</strong> A compound
              longer than a search region&rsquo;s side cannot be placed in it,
              so it is skipped <em>for that region</em> at docking rather than
              removed from the library. {facts.placement.regions.map((r) =>
                `${r.excluded} are too long for ${r.entry} ${r.region}`)
                .join(', ')}.{' '}
              {facts.placement.inNoRegion} fit no region at all and are
              therefore not screened; the rest are screened everywhere they
              fit.
            </p>
          )}
        </StepConclusion>
      )}
    </>
  )
}
