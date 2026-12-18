import { useMemo, useState } from 'react'
import { StepConclusion } from '../components/StepFrame.jsx'
import Modal from '../components/Modal.jsx'


const KNOWN = 'var(--accent)'
const GOOD = 'var(--good)'
const WARN = 'var(--danger)'
const AMBER = 'var(--warn)'
const MUTED = 'var(--ink-faint)'

const TIER_COLOUR = {
  chronic_plausible: GOOD,
  chronic_major_caveats: AMBER,
  acute_or_procedural_only: WARN,
  no_registry_studies: MUTED,
}

const TIER_SHORT = {
  chronic_plausible: 'Tier 1 · plausible longer-term use',
  chronic_major_caveats: 'chronic, major caveats',
  acute_or_procedural_only: 'acute / procedural only',
  no_registry_studies: '0 registry studies',
}

const CHARGE_COLOUR = {
  neutral: GOOD,
  cationic: KNOWN,
  zwitterionic: AMBER,
  anionic: WARN,
  strong_cationic: WARN,
}

const MD_LABEL = {
  stable: 'MD stable',
  moderate_drift: 'MD drift',
  unstable: 'MD unstable',
}

const MD_COLOUR = {
  stable: GOOD,
  moderate_drift: AMBER,
  unstable: WARN,
}

function fmt(v, d = 0) {
  return v == null ? '—' : Number(v).toLocaleString('en-GB', {
    minimumFractionDigits: d,
    maximumFractionDigits: d,
  })
}

function fmtAge(v) {
  if (v == null) return '—'
  if (v === 0) return 'birth'
  return `${fmt(v, v < 1 ? 2 : 0)} y`
}

function Sub12DossierModal({ drug, mdEntry, onClose }) {
  const fda = drug.fda || {}
  return (
    <Modal
      title={`${drug.name} — Paediatric & Binding Dossier`}
      subtitle={`${drug.id} · shortlist #${drug.rank} · ${drug.therapeuticClass} · FDA from ${fmtAge(drug.minAge)}`}
      onClose={onClose}
    >
      <div className="stats" style={{ marginBottom: 14 }}>
        <div className="stat">
          <div className="n" style={{ fontSize: 14, color: TIER_COLOUR[drug.chronicTier] || MUTED }}>
            {TIER_SHORT[drug.chronicTier] || drug.chronicTier}
          </div>
          <div className="k">Longer-term evidence tier</div>
        </div>
        <div className="stat">
          <div className="n" style={{ fontSize: 14, color: mdEntry ? MD_COLOUR[mdEntry.stability_tier] : MUTED }}>
            {mdEntry ? `${MD_LABEL[mdEntry.stability_tier]} (${mdEntry.lig_rmsd_10_25ns_mean.toFixed(2)} Å)` : 'Not simulated'}
          </div>
          <div className="k">
            {mdEntry
              ? `MM-GBSA ${mdEntry.mmgbsa_10_25ns_mean_kcal.toFixed(1)} kcal/mol · ${mdEntry.mean_hbonds_10_25ns.toFixed(2)} H-bonds`
              : `Docking CNNscore ${fmt(drug.cnnScore, 4)} · Vina ${fmt(drug.vinaKcal, 2)}`}
          </div>
        </div>
        <div className="stat">
          <div className="n" style={{ fontSize: 14 }}>{drug.paedStudies} trials</div>
          <div className="k">
            FDA from {fmtAge(drug.minAge)} · {drug.routes}
          </div>
        </div>
        <div className="stat">
          <div className="n" style={{ fontSize: 14, color: CHARGE_COLOUR[drug.chargeClass] || MUTED }}>
            {drug.chargeClass} (q {drug.refCharge >= 0 ? `+${drug.refCharge}` : drug.refCharge})
          </div>
          <div className="k">
            MW {fmt(drug.mw, 0)} · cLogP {fmt(drug.clogp, 2)} · TPSA {fmt(drug.tpsa, 0)}
          </div>
        </div>
      </div>

      <div style={{ fontSize: 13, lineHeight: 1.55 }}>
        <p style={{ margin: '0 0 8px' }}>
          <b>Approved paediatric use &amp; dosing:</b> {drug.paediatricIndication}{' '}
          <span className="muted">({drug.dosingPattern})</span>
        </p>
        <p style={{ margin: '0 0 8px' }}>
          <b>Contraindications ({drug.referenceLabel}):</b> {drug.contraindicationsSummary}
        </p>
        <p style={{ margin: '0 0 8px' }}>
          <b>Suitability for daily use over 10+ years in children:</b> {drug.chronicAssessment}
        </p>
        {mdEntry && (
          <p className="muted" style={{ margin: '0 0 10px', fontSize: 12 }}>
            <b>25 ns explicit-solvent MD:</b> {mdEntry.lig_rmsd_10_25ns_mean.toFixed(2)} &plusmn;{' '}
            {mdEntry.lig_rmsd_10_25ns_sd.toFixed(2)} Å (max {mdEntry.lig_rmsd_10_25ns_max.toFixed(2)} Å),{' '}
            MM-GBSA {mdEntry.mmgbsa_10_25ns_mean_kcal.toFixed(1)} &plusmn; {mdEntry.mmgbsa_10_25ns_sd_kcal.toFixed(1)} kcal/mol,{' '}
            closest to residue 132 = {mdEntry.min_dist_cys132_10_25ns_A.toFixed(2)} Å.
            Persistent H-bonds: {mdEntry.persistent_hbonds}.
          </p>
        )}
      </div>

      {fda.applicationNumber && (
        <div style={{ marginTop: 12, paddingTop: 10, borderTop: '1px solid var(--rule)' }}>
          <div className="k-head">
            Verbatim FDA prescribing information ({fda.applicationNumber}
            {fda.brandName ? ` · ${fda.brandName}` : ''}
            {fda.effectiveTime ? ` · effective ${fda.effectiveTime}` : ''})
          </div>
          {fda.boxedWarning && (
            <p className="note" style={{ fontSize: 12, borderLeftColor: WARN }}>
              <b style={{ color: WARN }}>BOXED WARNING: </b>{fda.boxedWarning}
            </p>
          )}
          {fda.indications && (
            <p className="muted" style={{ fontSize: 12, margin: '8px 0' }}>
              <b>Indications &amp; usage:</b> {fda.indications}
            </p>
          )}
          {fda.contraindications && (
            <p className="muted" style={{ fontSize: 12, margin: '8px 0' }}>
              <b>Contraindications:</b> {fda.contraindications}
            </p>
          )}
          {fda.warnings && (
            <p className="muted" style={{ fontSize: 12, margin: '8px 0' }}>
              <b>Warnings &amp; precautions:</b> {fda.warnings}
            </p>
          )}
          {fda.pediatricUse && (
            <p className="muted" style={{ fontSize: 12, margin: '8px 0 0' }}>
              <b>Pediatric use:</b> {fda.pediatricUse}
            </p>
          )}
        </div>
      )}
    </Modal>
  )
}

export default function ReportStage({ stage, onOpen, ready, facts }) {
  const { reportData: data, md: mdData, trackA, trackB } = facts
  const mdById = useMemo(() => Object.fromEntries(mdData.compounds.map(c => [c.parent_chembl_id,c])), [mdData])
  const [pageTab, setPageTab] = useState('summary')
  const [tierFilter, setTierFilter] = useState('all')
  const [openDrug, setOpenDrug] = useState(null)
  const [q, setQ] = useState('')
  const [chargeFilter, setChargeFilter] = useState('all')
  const [onlySub12, setOnlySub12] = useState(false)

  const sub12Rows = useMemo(() => {
    const list = data?.sub12 || []
    if (tierFilter === 'md_stable_chronic') {
      return list.filter((d) => d.chronicTier === 'chronic_plausible' && mdById[d.id]?.stability_tier === 'stable')
    }
    if (tierFilter === 'with_studies') return list.filter((d) => d.paedStudies > 0)
    if (tierFilter === 'all') return list
    return list.filter((d) => d.chronicTier === tierFilter)
  }, [data, tierFilter, mdById])


  const allRows = useMemo(() => {
    let list = data?.compounds || []
    if (chargeFilter !== 'all') list = list.filter((c) => c.chargeClass === chargeFilter)
    if (onlySub12) list = list.filter((c) => c.sub12)
    const needle = q.trim().toLowerCase()
    if (needle) list = list.filter((c) => c.name.toLowerCase().includes(needle))
    return list
  }, [data, chargeFilter, onlySub12, q])

  if (!data) {
    return (
      <>
        <h1>{stage.title}</h1>
        <p className="lede">{stage.subtitle}</p>
        <div className="card">
          <p className="muted" style={{ margin: 0 }}>Loading the final candidates…</p>
        </div>
      </>
    )
  }

  const s = data.summary
  const detail = openDrug && data.sub12.find((d) => d.name === openDrug)
  const rules = data.tissueRules

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

      {/* Clean 3-tab page organiser */}
      <div className="tabs" style={{ marginBottom: 18 }}>
        {[
          ['summary', '1 · Tracks A and B'],
          ['paed', `2 · Paediatric <12 y Review (${s.sub12Total})`],
          ['all100', `3 · Cartilage & All ${s.compounds} Drugs`],
        ].map(([k, label]) => (
          <button
            key={k}
            className={`tab ${pageTab === k ? 'active' : ''}`}
            onClick={() => setPageTab(k)}
          >
            {label}
          </button>
        ))}
      </div>

      {/* TAB 1: SUMMARY & TOP PICKS */}
      {pageTab === 'summary' && (
        <>
          <p className="note">These hypotheses require experimental validation. Stability refers to
            a simulated pose. Paediatric authorisation applies only to the labelled indication and duration.</p>
          {trackA.length > 0 && (
            <div className="card" style={{ marginBottom: 18, borderColor: GOOD, background: 'rgba(42, 157, 143, 0.05)' }}>
              <div className="k-head" style={{ color: GOOD }}>
                Track A · Tier 1 with stable simulated poses ({trackA.length})
              </div>
              <p className="muted" style={{ fontSize: 12, margin: '4px 0 12px' }}>
                Select a card to open its exported FDA prescribing &amp; 25 ns MD dossier in a popup.
              </p>
              <div style={{ display: 'grid', gridTemplateColumns: 'repeat(auto-fit, minmax(260px, 1fr))', gap: 12 }}>
                {trackA.map(c => data.sub12.find(row => row.id === c.parent_chembl_id)).map((d) => {
                  const md = mdById[d.id]
                  return (
                    <div
                      key={d.name} tabIndex={0} role="button" onKeyDown={e => { if (e.key === "Enter") setOpenDrug(d.name) }}
                      onClick={() => setOpenDrug(d.name)}
                      style={{
                        cursor: 'pointer',
                        background: 'var(--surface)',
                        border: `1.5px solid ${GOOD}`,
                        borderRadius: 9,
                        padding: '12px 14px',
                      }}
                    >
                      <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'baseline', gap: 8 }}>
                        <b style={{ fontSize: 15, color: 'var(--ink)' }}>{d.name}</b>
                        <span className="tag" style={{ background: 'rgba(42, 157, 143, 0.14)', color: GOOD, fontWeight: 700 }}>
                          ★ MD stable · #{d.rank}
                        </span>
                      </div>
                      <div className="muted" style={{ fontSize: 11.5, margin: '2px 0 8px' }}>
                        {d.therapeuticClass} · FDA from <b>{fmtAge(d.minAge)}</b> · {d.paedStudies} trials · {d.routes} · charge {d.refCharge} · cLogP {fmt(d.clogp,2)}
                      </div>
                      {md && (
                        <div className="mono" style={{ fontSize: 11.5, marginBottom: 8, color: GOOD }}>
                          {mdData.protocol.production_ns} ns MD · <b>{md.lig_rmsd_10_25ns_mean.toFixed(2)} ± {md.lig_rmsd_10_25ns_sd.toFixed(2)} Å</b> ·
                          MM-GBSA <b>{md.mmgbsa_10_25ns_mean_kcal.toFixed(1)} kcal/mol</b> ·
                          {md.mean_hbonds_10_25ns.toFixed(2)} H-bonds
                        </div>
                      )}
                      <div style={{ fontSize: 12, lineHeight: 1.45, color: 'var(--ink-soft)' }}>
                        <b>Approved use:</b> {d.paediatricIndication}
                      </div>
                      <div className="muted" style={{ fontSize: 11.5, marginTop: 6 }}>
                        <b>Duration and route</b> {d.dosingPattern}
                      </div>
                      <div className="note">
                        <b>Limitation</b> {facts.limitations[d.id]}
                      </div>
                      <div style={{ fontSize: 11.5, color: 'var(--accent)', fontWeight: 600, marginTop: 8 }}>
                        Open full FDA &amp; MD dossier →
                      </div>
                    </div>
                  )
                })}
              </div>
            </div>
          )}

          <h2>Track B · Stable blind oral candidates ({trackB.length})</h2>
          <p>These compounds entered simulation independently of the paediatric assessment.
            The table lists candidates in MM-GBSA order and shows the clinical limitations for each. Charge and cLogP are tissue heuristics.</p>
          <table><thead><tr><th>Drug</th><th>Rank</th><th>RMSD (Å)</th><th>MM-GBSA (kcal/mol)</th>
            <th>Charge</th><th>cLogP</th><th>FDA age</th><th>Trials</th><th>Limitation</th></tr></thead>
            <tbody>{trackB.map(c => {
              const d = data.compounds.find(row => row.id === c.parent_chembl_id)
              return <tr key={d.id}><td>{d.name}</td><td>{d.rank}</td>
                <td>{c.lig_rmsd_10_25ns_mean.toFixed(2)}</td><td>{c.mmgbsa_10_25ns_mean_kcal.toFixed(1)}</td>
                <td>{d.refCharge}</td><td>{fmt(d.clogp,2)}</td>
                <td>{d.minAge == null ? d.regulatory.replaceAll('_',' ') : fmtAge(d.minAge)}</td>
                <td>{d.paedStudies}</td><td>{facts.limitations[d.id]}</td></tr>
            })}</tbody></table>
          <button className="backlink" onClick={() => onOpen('md')}>Inspect the trajectories in Step 07</button>
          <StepConclusion
            headline={`${mdData.counts.stable} of ${mdData.counts.total} simulated poses met the stability criteria, including ${facts.groups.approved_control.filter(c => c.stability_tier === 'stable').length} approved controls.`}
          >
            <p>
              Nothing reported here is a treatment recommendation. Every candidate requires
              experimental biochemical validation against mutant IDH1 R132C (enzymatic IC50 and
              cellular D-2-HG reduction), off-target pharmacological assessment for long-term
              dosing in children, and direct cartilage pharmacokinetic measurement before any
              clinical step could be considered.
            </p>
          </StepConclusion>
        </>
      )}

      {/* TAB 2: PAEDIATRIC <12 Y REVIEW TABLE */}
      {pageTab === 'paed' && (
        <div className="card">
          <div className="k-head">
            All {fmt(s.sub12Total)} shortlisted drugs FDA-approved below age {fmt(s.ageCutoff)}
          </div>
          <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
            Click any row to open its exported FDA prescribing information, contraindications, and 25 ns MD
            results in an instant popup.
          </p>

          <div className="tabs" style={{ marginBottom: 12 }}>
            {[
              ['md_stable_chronic', `Track A (${trackA.length})`],
              ['with_studies', `all with studies (${s.sub12WithStudies})`],
              ['chronic_plausible', `Tier 1 · plausible longer-term use (${s.chronicPlausible})`],
              ['chronic_major_caveats', `chronic, major caveats (${s.chronicMajorCaveats})`],
              ['acute_or_procedural_only', `acute / procedural only (${s.acuteOrProceduralOnly})`],
              ['all', `include 0-study labels (${s.sub12Total})`],
            ].map(([k, label]) => (
              <button key={k} className={`tab ${tierFilter === k ? 'active' : ''}`}
                onClick={() => setTierFilter(k)}>{label}</button>
            ))}
          </div>

          <div className="tbl-wrap">
            <table>
              <thead>
                <tr>
                  <th className="num">Rank</th>
                  <th>Compound</th>
                  <th className="num">From age</th>
                  <th className="num">Trials</th>
                  <th>Route</th>
                  <th>Approved paediatric use</th>
                  <th>25 ns MD check</th>
                  <th>Evidence tier</th>
                  <th></th>
                </tr>
              </thead>
              <tbody>
                {sub12Rows.map((d) => {
                  const md = mdById[d.id]
                  const isTopPick = d.chronicTier === 'chronic_plausible' && md?.stability_tier === 'stable'
                  return (
                    <tr
                      key={d.name} tabIndex={0} onKeyDown={e => { if (e.key === "Enter") setOpenDrug(d.name) }}
                      style={{
                        cursor: 'pointer',
                        background: isTopPick ? 'rgba(42, 157, 143, 0.10)' : undefined,
                      }}
                      onClick={() => setOpenDrug(d.name)}
                    >
                      <td className="num">{d.rank}</td>
                      <td>
                        <b style={{ color: isTopPick ? GOOD : undefined }}>{d.name.toLowerCase()}</b>
                        <div className="muted" style={{ fontSize: 11 }}>{d.therapeuticClass}</div>
                        {isTopPick && (
                          <span className="tag" style={{ background: 'rgba(42, 157, 143, 0.16)', color: GOOD, fontWeight: 700, marginRight: 4 }}>
                            Track A
                          </span>
                        )}
                        {d.blackBox && <span className="tag warn" style={{ marginRight: 4 }}>black box</span>}
                        {d.site === 'flagged' && <span className="tag warn" style={{ marginRight: 4 }}>pose flagged</span>}
                      </td>
                      <td className="num mono" style={{ fontSize: 11.5 }}>{fmtAge(d.minAge)}</td>
                      <td className="num">{d.paedStudies}</td>
                      <td className="muted" style={{ fontSize: 11.5 }}>{d.routes}</td>
                      <td style={{ fontSize: 12, maxWidth: 220 }}>{d.paediatricIndication}</td>
                      <td className="mono" style={{ fontSize: 11, color: md ? MD_COLOUR[md.stability_tier] : MUTED }}>
                        {md ? `${MD_LABEL[md.stability_tier]} (${md.lig_rmsd_10_25ns_mean.toFixed(1)} Å)` : '—'}
                      </td>
                      <td className="mono" style={{ fontSize: 11, color: TIER_COLOUR[d.chronicTier] || MUTED }}>
                        {TIER_SHORT[d.chronicTier] || d.chronicTier}
                      </td>
                      <td style={{ fontSize: 11.5, color: 'var(--accent)', fontWeight: 600, whiteSpace: 'nowrap' }}>
                        Dossier →
                      </td>
                    </tr>
                  )
                })}
              </tbody>
            </table>
          </div>
        </div>
      )}

      {/* TAB 3: CARTILAGE PROPERTIES & FULL 100 TABLE */}
      {pageTab === 'all100' && (
        <>
          <div className="card" style={{ marginBottom: 16 }}>
            <div className="k-head">Cartilage-penetration properties (physicochemical heuristics)</div>
            <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
              Growth-plate cartilage carries a dense fixed negative charge.
              Charge may influence partitioning into cartilage. Neither charge nor cLogP measures penetration.
            </p>
            <div className="stats" style={{ marginBottom: 0 }}>
              <div className="stat">
                <div className="n" style={{ color: GOOD }}>{fmt(s.chargeClasses.neutral || 0)}</div>
                <div className="k">neutral at pH {facts.protonation.ph} (priority class)</div>
              </div>
              <div className="stat">
                <div className="n" style={{ color: KNOWN }}>{fmt(s.chargeClasses.cationic || 0)}</div>
                <div className="k">monovalent cationic (+1)</div>
              </div>
              <div className="stat">
                <div className="n" style={{ color: WARN }}>{fmt(s.chargeClasses.anionic || 0)}</div>
                <div className="k">anionic (potential exclusion)</div>
              </div>
              <div className="stat"><div className="n">{s.chargeClasses.strong_cationic}</div>
                <div className="k">strong cations</div></div>
              <div className="stat"><div className="n">{s.chargeClasses.zwitterionic}</div>
                <div className="k">zwitterions</div></div>
              <div className="stat">
                <div className="n">{fmt(s.clogpBands.moderate || 0)}</div>
                <div className="k">moderate cLogP ({rules.clogp_moderate_min}–{rules.clogp_moderate_max})</div>
              </div>
            </div>
          </div>

          <div className="card">
            <div className="k-head">All {fmt(s.compounds)} shortlisted drugs across all three axes</div>
            <p className="muted" style={{ fontSize: 12, margin: '4px 0 10px' }}>
              Click any paediatric &lt;12 y row to open its full FDA &amp; MD dossier popup.
            </p>
            <input className="search" value={q} onChange={(e) => setQ(e.target.value)}
              placeholder="Search drug by name…" />
            <div className="toggles" style={{ marginBottom: 10 }}>
              <label>
                <input type="checkbox" checked={onlySub12}
                  onChange={(e) => setOnlySub12(e.target.checked)} />
                FDA-established below age {fmt(s.ageCutoff)} only
              </label>
            </div>
            <div className="tabs" style={{ marginBottom: 10 }}>
              {['all', 'neutral', 'cationic', 'anionic', 'zwitterionic', 'strong_cationic']
                .filter((k) => k === 'all' || s.chargeClasses[k])
                .map((k) => (
                  <button key={k} className={`tab ${chargeFilter === k ? 'active' : ''}`}
                    onClick={() => setChargeFilter(k)}>
                    {k === 'all' ? `all (${s.compounds})` : `${k} (${s.chargeClasses[k]})`}
                  </button>
                ))}
            </div>

            <div className="tbl-wrap">
              <table>
                <thead>
                  <tr>
                    <th className="num">Rank</th>
                    <th>Compound</th>
                    <th className="num">CNNscore</th>
                    <th>25 ns MD</th>
                    <th className="num">MW</th>
                    <th>Charge</th>
                    <th>Route</th>
                    <th>FDA label</th>
                    <th className="num">Age</th>
                  </tr>
                </thead>
                <tbody>
                  {allRows.map((c) => {
                    const md = mdById[c.id]
                    return (
                      <tr
                        key={c.name} tabIndex={c.sub12 ? 0 : undefined} onKeyDown={e => { if (c.sub12 && e.key === 'Enter') setOpenDrug(c.name) }}
                        style={{ cursor: c.sub12 ? 'pointer' : 'default' }}
                        onClick={() => c.sub12 && setOpenDrug(c.name)}
                      >
                        <td className="num">{c.rank}</td>
                        <td>
                          <b style={{ color: c.control ? KNOWN : undefined }}>{c.name.toLowerCase()}</b>
                          {c.control && <span className="tag" style={{ marginLeft: 5 }}>control</span>}
                          {c.blackBox && <span className="tag warn" style={{ marginLeft: 5 }}>BBW</span>}
                          {c.withdrawn && <span className="tag warn" style={{ marginLeft: 5 }}>withdrawn</span>}
                        </td>
                        <td className="num mono" style={{ fontSize: 11.5 }}>{fmt(c.cnnScore, 4)}</td>
                        <td className="mono" style={{ fontSize: 11, color: md ? MD_COLOUR[md.stability_tier] : MUTED }}>
                          {md ? `${MD_LABEL[md.stability_tier]} (${md.lig_rmsd_10_25ns_mean.toFixed(1)} Å)` : '—'}
                        </td>
                        <td className="num">{fmt(c.mw, 0)}</td>
                        <td className="mono" style={{ fontSize: 11, color: CHARGE_COLOUR[c.chargeClass] || MUTED }}>
                          {c.chargeClass}
                        </td>
                        <td className="muted" style={{ fontSize: 11 }}>{c.routes}</td>
                        <td className="mono" style={{ fontSize: 11 }}>{c.regulatory}</td>
                        <td className="num mono" style={{ fontSize: 11 }}>{fmtAge(c.minAge)}</td>
                      </tr>
                    )
                  })}
                </tbody>
              </table>
            </div>
          </div>
        </>
      )}

      {/* Instant popup modal — works from ANY tab without scrolling */}
      {detail && (
        <Sub12DossierModal
          drug={detail}
          mdEntry={mdById[detail.id]}
          onClose={() => setOpenDrug(null)}
        />
      )}
    </>
  )
}
