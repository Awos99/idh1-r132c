import { useState } from 'react'
import { fmt } from '../format.js'
import { Band } from './StepFrame.jsx'
import Verdict from './Verdict.jsx'
import Modal from './Modal.jsx'

const KNOWN = 'var(--accent)'
const GOOD = 'var(--good)'
const AMBER = 'var(--warn)'
const WARN = 'var(--danger)'
const MUTED = 'var(--ink-faint)'

const TIER_META = {
  stable: { label: 'Stable', color: GOOD },
  moderate_drift: { label: 'Moderate drift', color: AMBER },
  unstable: { label: 'Unstable', color: WARN },
}

const COHORT_LABEL = {
  weak_control_idh2: 'IDH2 comparator',
  approved_control: 'Approved control',
  primary_blind_go2: 'Top oral candidate',
  secondary_paediatric_sub12: 'Paediatric <12 y',
}


/**
 * Simple inline SVG chart of ligand movement (RMSD, in Å) over 0–25 ns.
 * Drawn without external chart libraries to match the rest of the viewer.
 */
function RmsdChart({ compound, protocol, width = 620, height = 185 }) {
  const [start, end] = protocol.analysis_window_ns
  const { stable_mean: guide, drift_mean: upper } = protocol.stability
  const pts = compound?.timeseries || []
  if (!pts.length) return null
  const pad = { l: 44, r: 16, t: 18, b: 30 }
  const maxY = Math.max(upper, Math.ceil(Math.max(...pts.map((p) => p.lig_rmsd)) + 0.5))
  const sx = (t) => pad.l + (t / protocol.production_ns) * (width - pad.l - pad.r)
  const sy = (v) => height - pad.b - (v / maxY) * (height - pad.t - pad.b)

  const ligPath = pts.map((p, i) => `${i === 0 ? 'M' : 'L'}${sx(p.t).toFixed(1)},${sy(p.lig_rmsd).toFixed(1)}`).join(' ')
  const caPath = pts.map((p, i) => `${i === 0 ? 'M' : 'L'}${sx(p.t).toFixed(1)},${sy(p.ca_rmsd).toFixed(1)}`).join(' ')
  const tierColor = TIER_META[compound.stability_tier]?.color || KNOWN

  return (
    <svg
      viewBox={`0 0 ${width} ${height}`}
      width="100%"
      style={{ maxWidth: width, display: 'block', marginTop: 8 }}
      role="img"
      aria-label={`${protocol.production_ns} ns movement curve for ${compound.pref_name}`}
    >
      {/* Equilibrated 10–25 ns measurement window */}
      <rect
        x={sx(start)}
        y={pad.t}
        width={sx(end) - sx(start)}
        height={height - pad.t - pad.b}
        fill={GOOD}
        fillOpacity={0.07}
      />
      <text x={sx((start + end) / 2)} y={pad.t + 11} textAnchor="middle" fontSize="9.5" fill={GOOD}>
        equilibrated window ({start}–{end} ns)
      </text>

      {/* 2.5 Å stability guide line */}
      <line
        x1={pad.l}
        y1={sy(guide)}
        x2={width - pad.r}
        y2={sy(guide)}
        stroke={AMBER}
        strokeDasharray="4 3"
        strokeWidth="1"
      />
      <text x={width - pad.r - 2} y={sy(guide) - 4} textAnchor="end" fontSize="9" fill={AMBER}>
        {guide} Å mean limit
      </text>

      {/* Axes */}
      <line x1={pad.l} y1={height - pad.b} x2={width - pad.r} y2={height - pad.b} stroke="#cbc8bf" />
      <line x1={pad.l} y1={pad.t} x2={pad.l} y2={height - pad.b} stroke="#cbc8bf" />

      {/* Protein backbone RMSD (subtle grey) */}
      <path d={caPath} fill="none" stroke="#b9b6ad" strokeWidth="1.2" strokeDasharray="2 2" />
      {/* Ligand movement curve */}
      <path d={ligPath} fill="none" stroke={tierColor} strokeWidth="2" />

      {/* Y ticks */}
      {[0, maxY / 2, maxY].map((v) => (
        <text key={v} x={pad.l - 6} y={sy(v) + 3} textAnchor="end" fontSize="9.5" fill="#8d8b84">
          {v.toFixed(1)} Å
        </text>
      ))}
      {/* X ticks */}
      {Array.from({ length: 6 }, (_, i) => protocol.production_ns * i / 5).map((t) => (
        <text key={t} x={sx(t)} y={height - pad.b + 13} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
          {t} ns
        </text>
      ))}
      <text x={(width + pad.l) / 2} y={height - 3} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
        simulation time in water (nanoseconds)
      </text>
    </svg>
  )
}

const SCORE_LABELS = {
  consensus_cs_cv: 'Consensus (CNNscore + CNN_VS)',
  cnn_score: 'CNNscore (AI pose quality, 0–1)',
  cnn_vs: 'CNN_VS (AI pose × affinity)',
  consensus_cs_vina: 'Consensus (CNNscore + AutoDock Vina)',
  cnn_affinity: 'CNNaffinity (AI predicted affinity)',
  vina_neg: 'Classical Vina (AutoDock Vina kcal/mol)',
}

const BENCH_META = {
  vs_library_decoys: { label: 'Matched drugs', explain: 'Property-matched approved drugs, the primary benchmark.' },
  vs_all_negatives: { label: 'All negatives', explain: 'Matched drugs combined with experimentally measured inactives.' },
  vs_measured_inactives: { label: 'Measured inactives', explain: 'Compounds with measured inactivity against mutant IDH1.' },
}

export function ValidationPhase1({ facts }) {
  const d = facts.validationAudit
  const [bench, setBench] = useState('vs_library_decoys')
  if (!d) return null
  const enr = d.enrichment
  const sv = d.seedVariance
  const s = sv.summary

  // Filter to the chosen benchmark and sort BEST -> WORST by early enrichment (BEDROC20, then EF1%, then AUC)
  const sortedRows = (enr.metrics || [])
    .filter((m) => m.benchmark === bench)
    .sort((a, b) =>
      (Number(b.bedroc_20) - Number(a.bedroc_20))
      || (Number(b.ef_1pct) - Number(a.ef_1pct))
      || (Number(b.roc_auc) - Number(a.roc_auc))
    )
  const maxBedroc = Math.max(...sortedRows.map((r) => Number(r.bedroc_20)), 0.01)

  return (
    <>
      <Band hint="Independent ChEMBL benchmark">
        Independent accuracy benchmark
      </Band>
      <div className="card">
        <div className="k-head">Which score best recovers known R132C inhibitors?</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          To avoid judging our scoring method only on the three approved drugs, we built an independent test set
          of <b>{enr.activesR132C} diverse experimental IDH1-R132C inhibitors</b> (from ChEMBL, all &le;200 nM)
          mixed with <b>{enr.measuredInactives} known inactive compounds</b> and{' '}
          <b>{enr.matchedLibraryDecoys} size-matched approved drugs</b>.
          Rows below are <b>ranked best to worst</b> by early enrichment (<b>BEDROC20</b>) — how reliably real
          inhibitors rise to the very top of the list.
        </p>

        <details className="listing" style={{ margin: '0 0 14px' }}>
          <summary>How the {enr.activesR132C + enr.measuredInactives + enr.matchedLibraryDecoys} scored compounds were selected</summary>
          <div>
            <ul>
              <li>
                <b>{enr.activesR132C} R132C actives</b> Exact IC50/Ki &le; 200 nM in R132C assays, excluding the
                3 approved drugs (strictly unseen controls) and diversity-clustered (Morgan ECFP4 Tanimoto &lt; 0.45)
                so no single chemical series is double-counted.
              </li>
              <li>
                <b>{enr.measuredInactives} measured inactives</b> Experimentally tested in mutant-IDH1 assays with IC50/Ki &ge; 10 &micro;M,
                never active (&le; 5 &micro;M) in any other mutant-IDH1 assay, structurally distinct from all actives
                (Tanimoto &lt; 0.50) and diversity-clustered (&lt; 0.45).
              </li>
              <li>
                <b>{enr.matchedLibraryDecoys} matched decoys</b> Up to 10 per active drawn from our screened approved-drug
                library (excluding any ChEMBL IDH1 record, Tanimoto &lt; 0.35 to actives), matched on molecular weight,
                cLogP, H-bond donors/acceptors, rotatable bonds, and formal charge.
              </li>
            </ul>
            <p>Actives and measured inactives were prepared at pH {facts.protonation.ph}
              and docked in {facts.regions.list.join(', ')}.</p>
          </div>
        </details>

        <div className="tabs" style={{ marginBottom: 8 }}>
          {Object.entries(BENCH_META).map(([k, info]) => (
            <button
              key={k}
              className={`tab ${bench === k ? 'active' : ''}`}
              onClick={() => setBench(k)}
            >
              {info.label}
            </button>
          ))}
        </div>
        <p className="note" style={{ margin: '0 0 12px', fontSize: 12.5 }}>
          <b>What this test compares:</b> {BENCH_META[bench]?.explain}
        </p>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th className="num">Rank</th>
                <th>Scoring method</th>
                <th style={{ minWidth: 150 }}>Early focus (BEDROC20)</th>
                <th className="num">Top 1% lift (EF 1%)</th>
                <th className="num">Top 5% lift (EF 5%)</th>
                <th className="num">Overall (ROC AUC)</th>
              </tr>
            </thead>
            <tbody>
              {sortedRows.map((m, i) => {
                const isWinner = m.score === 'consensus_cs_cv'
                const bed = Number(m.bedroc_20)
                const pct = Math.max(4, Math.round((bed / maxBedroc) * 100))
                return (
                  <tr key={m.score} className={isWinner ? 'highlight' : ''}>
                    <td className="num"><b>#{i + 1}</b></td>
                    <td>
                      <b style={{ color: isWinner ? GOOD : undefined }}>
                        {SCORE_LABELS[m.score] || m.score}
                      </b>
                      {isWinner && (
                        <span className="tag" style={{ marginLeft: 8, color: GOOD, borderColor: GOOD, fontWeight: 700 }}>
                          ★ Chosen for screen
                        </span>
                      )}
                    </td>
                    <td>
                      <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
                        <div style={{ flex: 1, height: 10, background: 'var(--rule)', borderRadius: 4, overflow: 'hidden' }}>
                          <div style={{
                            width: `${pct}%`,
                            height: '100%',
                            background: isWinner ? GOOD : m.score === 'vina_neg' ? WARN : KNOWN,
                            borderRadius: 4,
                          }} />
                        </div>
                        <span className="mono" style={{ minWidth: 42, textAlign: 'right', fontWeight: isWinner ? 700 : 400 }}>
                          {bed.toFixed(3)}
                        </span>
                      </div>
                    </td>
                    <td className="num"><b>{Number(m.ef_1pct).toFixed(2)}×</b></td>
                    <td className="num">{Number(m.ef_5pct).toFixed(2)}×</td>
                    <td className="num">{Number(m.roc_auc).toFixed(4)}</td>
                  </tr>
                )
              })}
            </tbody>
          </table>
        </div>

        <Verdict label="Selected screen score" figures={[
          { n: facts.consensus.ef_1pct + '×', k: 'EF1% against matched drugs' },
          { n: Number(facts.consensus.bedroc_20).toFixed(3), k: 'BEDROC20 against matched drugs' },
          { n: enr.metrics.find(m => m.score === 'consensus_cs_cv' && m.benchmark === 'vs_all_negatives').ef_1pct + '×', k: 'EF1% against all negatives' },
        ]}>
          <p>The equal-weight percentile consensus of CNNscore and CNN_VS was chosen for early enrichment
            against matched drugs. The order can differ for other benchmarks and metrics.</p>
        </Verdict>
      </div>

      <Band hint="checking how sensitive the ranking is to random starting seeds">
        Repeatability check ({s.nRuns} runs in total)
      </Band>
      <div className="card">
        <div className="k-head">Why we treat the shortlist as an unordered pool</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Docking uses Monte Carlo random starting points, so re-running the exact same molecule with a different
          random seed can shift its pose and score. To measure how big that wobble is, we re-docked{' '}
          <b>{s.nCompounds} shortlisted drugs</b> across all 3 pockets with <b>3 independent random seeds</b>{' '}
          (<b>{s.nRuns} runs</b> total; full screen itself used a fixed deterministic seed for reproducibility).
        </p>

        <div className="stats" style={{ marginBottom: 12 }}>
          <div className="stat">
            <div className="n">{s.nRuns}</div>
            <div className="k">{s.nCompounds} drugs × 3 pockets × 3 random seeds</div>
          </div>
          <div className="stat">
            <div className="n">&plusmn;{s.medianCnnSd.toFixed(4)}</div>
            <div className="k">median CNNscore wobble (max &plusmn;{s.maxCnnSd.toFixed(3)})</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: AMBER }}>{Math.round(s.medianCnnSd / s.adjacentGapRef)}×</div>
            <div className="k">wider than the ~{s.adjacentGapRef} gap between neighbouring top ranks</div>
          </div>
          <div className="stat">
            <div className="n">{s.spearman01}–{s.spearman02}</div>
            <div className="k">seed-to-seed Spearman &rho; (Kendall &tau; = {s.kendall01})</div>
          </div>
        </div>

        {sv.topScatter?.length > 0 && (
          <details className="listing" style={{ marginTop: 6 }}>
            <summary>See the {sv.topScatter.length} drugs with the largest seed-to-seed wobble</summary>
            <div className="tbl-wrap" style={{ marginTop: 8 }}>
              <table className="tbl">
                <thead>
                  <tr>
                    <th>Drug</th>
                    <th className="num">Seed 0</th>
                    <th className="num">Seed 1</th>
                    <th className="num">Seed 2</th>
                    <th className="num">SD</th>
                    <th className="num">Range</th>
                  </tr>
                </thead>
                <tbody>
                  {sv.topScatter.map((r) => (
                    <tr key={r.parent_chembl_id}>
                      <td><b>{r.pref_name}</b></td>
                      <td className="num">{Number(r.cnn_s0).toFixed(3)}</td>
                      <td className="num">{Number(r.cnn_s1).toFixed(3)}</td>
                      <td className="num">{Number(r.cnn_s2).toFixed(3)}</td>
                      <td className="num" style={{ color: AMBER, fontWeight: 600 }}>
                        &plusmn;{Number(r.cnn_sd).toFixed(3)}
                      </td>
                      <td className="num">{Number(r.cnn_range).toFixed(3)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </details>
        )}
        <Verdict kind="limit" label="What this means for reading our shortlist">
          <p>
            Search noise can exceed the separation between adjacent ranks. The {facts.screen.shortlist}
            shortlisted drugs form an unordered pool for review. Membership near the cut may vary with the seed.
          </p>
        </Verdict>
      </div>
    </>
  )
}

export function ScreeningPhase1({ facts }) {
  const { wtCounterdock: wt, orthogonal: o } = facts.screenAudit
  return <section className="card">
    <h2>Closed wild-type IDH1 (1T0L)</h2>
    <p>Positive Vina scores indicate a clash with the closed conformation.
      This test cannot establish biological selectivity against wild-type IDH1.</p>
    <div className="inputs">
      <div className="ii"><b>{wt.positiveClashes} / {wt.nAssessed}</b>positive Vina scores</div>
      <div className="ii"><b>{wt.medianDeltaCnn}</b>median ΔCNNscore (mutant minus wild type)</div>
      <div className="ii"><b>{wt.medianDeltaVina} kcal/mol</b>median ΔVina (wild type minus mutant)</div>
    </div>
    <p>Approved controls · {wt.controls.map(r => `${r.pref_name} ${Number(r.wt_vina_kcal).toFixed(2)}`).join(' · ')} kcal/mol</p>
    <details className="listing"><summary>Inspect all {wt.nAssessed} counter-docking results</summary>
      <table><thead><tr><th>Rank</th><th>Drug</th><th>WT Vina (kcal/mol)</th><th>ΔVina</th><th>ΔCNNscore</th></tr></thead>
        <tbody>{wt.rows.map(r => <tr key={r.parent_chembl_id}><td>{r.site_rank}</td><td>{r.pref_name}</td>
          <td>{r.wt_vina_kcal}</td><td>{r.delta_vina_wt_minus_mut}</td><td>{r.delta_cnn_mut_minus_wt}</td></tr>)}</tbody>
      </table>
    </details>
    <p>Route and alert checks found {o.deliverability.systemic_approved} systemic approvals,
      {' '}{o.painsCount} PAINS alerts and {o.mdEligible} eligible systemic candidates before oral selection.</p>
  </section>
}

export function ScreeningBoltzSteered({ facts }) {
  const d = facts.boltz
  const controls = d.rows.filter(r => ['approved_control', 'weak_control_idh2'].includes(r.cohort))
  const shifts = d.rows.map(r => Number(r.relax_lig_rmsd_A)).filter(x => x > 0)
  const [expanded, setExpanded] = useState(false)
  const finalIds = new Set(facts.sites.rows.map(r => r.id))
  const overlap = ids => ids.filter(id => finalIds.has(id)).length
  const paired = d.rows.filter(r => r.unsteered_p_binder)
  const shown = expanded ? d.rows : d.rows.slice(0, 10)

  return (
    <>
      <Band hint="Matched sub-pocket steering">Boltz-2 co-folding</Band>
      <div className="card">
        <p>The {facts.md.counts.total} MD compounds and an additional IDH2 comparator were assessed
          with {d.diffusionSamples} diffusion samples per complex and a {d.maxDistanceA} Å pocket constraint.
          Local relaxation shifted the {shifts.length} adjusted ligands by {Math.min(...shifts).toFixed(2)}–{Math.max(...shifts).toFixed(2)} Å.</p>

        <div className="stats" style={{ marginBottom: 12 }}>
          <div className="stat">
            <div className="n" style={{ color: GOOD }}>{d.allostericCount} / {d.n}</div>
            <div className="k">placed cleanly in the allosteric pocket</div>
          </div>
          <div className="stat">
            <div className="n">{d.posebustersPass} → {d.posebustersRelaxedPass ?? d.posebustersPass} / {d.n}</div>
            <div className="k">valid geometry after brief energy relaxation</div>
          </div>
          <div className="stat">
            <div className="n">{d.rows.filter(r => Number(r.steered_atoms_near_132) > 0).length}</div>
            <div className="k">poses contacting residue 132</div>
          </div>
        </div>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th className="num">Steered rank</th>
                <th>Drug</th>
                <th>Group</th>
                <th>Sub-pocket</th>
                <th className="num">Steered binder probability</th>
                <th>Geometry (relaxed)</th>
              </tr>
            </thead>
            <tbody>
              {shown.map((r) => (
                <tr key={r.pref_name}>
                  <td className="num">{r.steered_boltz_rank}</td>
                  <td><b>{r.pref_name}</b></td>
                  <td className="muted" style={{ fontSize: 12 }}>{COHORT_LABEL[r.cohort] || r.cohort}</td>
                  <td><code style={{ fontSize: 11 }}>{r.steered_pocket || 'Unavailable'}</code></td>
                  <td className="num">{r.steered_p_binder ? Number(r.steered_p_binder).toFixed(3) : '—'}</td>
                  <td>
                    <span className="tag" style={{ color: GOOD }}>
                      {r.steered_posebusters_relaxed || r.steered_posebusters_raw}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        {d.rows.length > 10 && (
          <button className="tab" style={{ marginTop: 10 }} onClick={() => setExpanded((v) => !v)}>
            {expanded ? 'Show top 10 only' : `Show all ${d.rows.length} compounds`}
          </button>
        )}

        <details className="listing">
          <summary>Compare with the earlier unsteered run ({paired.length} matched compounds)</summary>
          <p>The earlier run used a different shortlist. Of the {finalIds.size} drugs on the final
            shortlist, {overlap(d.unsteered.submitted)} were submitted and {overlap(d.unsteered.scored)} returned
            results. The table compares only compounds present in both runs, including the additional comparator.
            Both geometry columns show the raw PoseBusters verdict before relaxation.</p>
          <div className="tbl-wrap">
            <table className="tbl">
              <thead><tr><th>Compound</th><th>Unsteered probability</th><th>Steered probability</th>
                <th>Unsteered geometry</th><th>Steered geometry</th></tr></thead>
              <tbody>{paired.map(r => <tr key={r.parent_chembl_id}>
                <td>{r.pref_name}</td><td>{Number(r.unsteered_p_binder).toFixed(3)}</td>
                <td>{Number(r.steered_p_binder).toFixed(3)}</td>
                <td>{r.unsteered_posebusters}</td><td>{r.steered_posebusters_raw}</td>
              </tr>)}</tbody>
            </table>
          </div>
        </details>

        <Verdict kind="limit" label="Why AI co-folding was not enough on its own">
          <p>
            {controls.map(r => `${r.pref_name} #${r.steered_boltz_rank} (p = ${Number(r.steered_p_binder).toFixed(3)})`).join(' · ')}.
            The control ordering limits confidence in the affinity predictions. These scores did not filter the shortlist.
          </p>
        </Verdict>
      </div>
    </>
  )
}

/**
 * High-level 22-drug scatter plot: Movement (RMSD, Å) vs. Binding Energy (MM-GBSA).
 * Top-left quadrant = tightly bound AND stable in water. Clicking any dot selects that drug.
 */
function MdQuadrantPlot({ protocol, compounds, selectedId, onSelect, width = 620, height = 240 }) {
  if (!compounds?.length) return null
  const pad = { l: 54, r: 22, t: 22, b: 36 }
  const { stable_mean: guide, drift_mean: upper } = protocol.stability
  const maxX = Math.max(upper + 1.5, Math.ceil(Math.max(...compounds.map((c) => c.lig_rmsd_10_25ns_mean)) + 0.5))
  const minY = Math.floor(Math.min(...compounds.map((c) => c.mmgbsa_10_25ns_mean_kcal)) / 5) * 5 - 3
  const maxY = -15
  const sx = (x) => pad.l + (x / maxX) * (width - pad.l - pad.r)
  // Stronger (more negative) binding energy at the TOP so "up-left = best"
  const sy = (y) => pad.t + ((y - minY) / (maxY - minY || 1)) * (height - pad.t - pad.b)


  return (
    <div style={{ margin: '10px 0 14px' }}>
      <div style={{ fontSize: 12, fontWeight: 600, marginBottom: 4 }}>
        {compounds.length} simulations · mean ligand RMSD and MM-GBSA energy. Select a point or table row for its trajectory.
      </div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        width="100%"
        style={{ maxWidth: width, display: 'block', background: 'var(--paper)', borderRadius: 8, border: '1px solid var(--rule)' }}
        role="img"
        aria-label="Scatter plot of ligand movement versus equilibrated binding energy for the MD cohort"
      >
        {/* Unstable zone (>4.0 Å) */}
        <rect
          x={sx(upper)}
          y={pad.t}
          width={width - pad.r - sx(upper)}
          height={height - pad.t - pad.b}
          fill={WARN}
          fillOpacity={0.06}
        />
        <text x={width - pad.r - 4} y={pad.t + 13} textAnchor="end" fontSize="9.5" fill={WARN}>
          Unstable (&gt;{upper} Å)
        </text>

        {/* Stability cutoff line at 2.5 Å */}
        <line x1={sx(guide)} y1={pad.t} x2={sx(guide)} y2={height - pad.b} stroke={AMBER} strokeDasharray="4 3" strokeWidth="1" />
        {/* Axes */}
        <line x1={pad.l} y1={height - pad.b} x2={width - pad.r} y2={height - pad.b} stroke="#cbc8bf" />
        <line x1={pad.l} y1={pad.t} x2={pad.l} y2={height - pad.b} stroke="#cbc8bf" />

        {/* Y ticks */}
        {[-60, -45, -30, -20].filter((v) => v >= minY && v <= maxY).map((v) => (
          <g key={v}>
            <line x1={pad.l} y1={sy(v)} x2={width - pad.r} y2={sy(v)} stroke="var(--rule)" strokeWidth="0.6" />
            <text x={pad.l - 6} y={sy(v) + 3} textAnchor="end" fontSize="9.5" fill="#8d8b84">
              {v}
            </text>
          </g>
        ))}
        {/* X ticks */}
        {[0, 1, 2, guide, upper, 6, 8].filter((v) => v <= maxX).map((v) => (
          <text key={v} x={sx(v)} y={height - pad.b + 13} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
            {v} Å
          </text>
        ))}

        {/* Axis titles */}
        <text x={(width + pad.l) / 2} y={height - 4} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
          Mean ligand RMSD (Å) · {protocol.analysis_window_ns.join("–")} ns
        </text>
        <text
          x={14}
          y={(height - pad.b + pad.t) / 2}
          textAnchor="middle"
          fontSize="9.5"
          fill="#8d8b84"
          transform={`rotate(-90 14 ${(height - pad.b + pad.t) / 2})`}
        >
          Binding energy (kcal/mol) — higher is tighter
        </text>

        {/* Data points */}
        {compounds.map((c) => {
          const cx = sx(c.lig_rmsd_10_25ns_mean)
          const cy = sy(c.mmgbsa_10_25ns_mean_kcal)
          const isSel = c.parent_chembl_id === selectedId
          const color =
            c.cohort === 'approved_control'
              ? KNOWN
              : c.cohort === 'secondary_paediatric_sub12'
                ? AMBER
                : GOOD
          return (
            <g key={c.parent_chembl_id} style={{ cursor: 'pointer' }} onClick={() => onSelect(c.parent_chembl_id)}>
              <circle
                cx={cx}
                cy={cy}
                r={isSel ? 6.5 : c.cohort === 'approved_control' ? 5.5 : 4.5}
                fill={color}
                fillOpacity={0.9}
                stroke={isSel ? 'var(--ink)' : '#fff'}
                strokeWidth={isSel ? 2 : 1}
              />
              <title>{c.pref_name} · {TIER_META[c.stability_tier].label}</title>
              {isSel && (
                <text
                  x={cx + (cx > width - 110 ? -8 : 7)}
                  y={cy + 3}
                  textAnchor={cx > width - 110 ? 'end' : 'start'}
                  fontSize="9"
                  fontWeight={isSel || c.cohort === 'approved_control' ? '700' : '500'}
                  fill="var(--ink)"
                >
                  {c.pref_name.toLowerCase()}
                </text>
              )}
            </g>
          )
        })}
      </svg>
      <div className="muted" style={{ fontSize: 11, marginTop: 5, display: 'flex', gap: 14, flexWrap: 'wrap' }}>
        <span style={{color: KNOWN}}>● Approved control</span>
        <span style={{color: GOOD}}>● Blind oral</span>
        <span style={{color: AMBER}}>● Paediatric Tier 1</span>
      </div>
    </div>
  )
}

export function ScreeningMDProduction({ facts }) {
  const d = facts.md
  const controls = facts.groups.approved_control
  const { stable_mean: guide, stable_max: peak, drift_mean: upper } = d.protocol.stability
  const [cohortFilter, setCohortFilter] = useState('all')
  const [mdSort, setMdSort] = useState('tier_energy')
  const [selectedId, setSelectedId] = useState(null)

  if (!d) return null

  const compounds = d.compounds || []
  const tierRank = { stable: 0, moderate_drift: 1, unstable: 2 }
  const filtered = compounds
    .filter((c) => {
      if (cohortFilter === 'all') return true
      if (cohortFilter === 'stable') return c.stability_tier === 'stable'
      return c.cohort === cohortFilter
    })
    .sort((a, b) => {
      if (mdSort === 'rmsd') return a.lig_rmsd_10_25ns_mean - b.lig_rmsd_10_25ns_mean
      if (mdSort === 'energy') return a.mmgbsa_10_25ns_mean_kcal - b.mmgbsa_10_25ns_mean_kcal
      if (mdSort === 'rank') return a.consensus_site_rank - b.consensus_site_rank
      return (tierRank[a.stability_tier] - tierRank[b.stability_tier])
        || (a.mmgbsa_10_25ns_mean_kcal - b.mmgbsa_10_25ns_mean_kcal)
    })

  const selected = selectedId ? compounds.find((c) => c.parent_chembl_id === selectedId) : null

  return (
    <>
      <Band hint="Single trajectory per compound">Pose stability in water</Band>
      <div className="card">
        <p>Stability requires a mean ligand RMSD ≤{guide} Å and a maximum ≤{peak} Å over
          the {d.protocol.analysis_window_ns.join('–')} ns window. A mean above {upper} Å is unstable.
          Other poses show moderate drift, including transient excursions above the maximum.
          These classifications describe movement relative to the docked pose.</p>
        <details className="listing"><summary>Simulation and energy protocol</summary>
          <p>{d.protocol.engine} · {d.protocol.forcefield}</p>
          <p>{d.protocol.equilibration}. Production ran for {d.protocol.production_ns} ns.</p>
          <p>Single-trajectory MM-GBSA used {compounds[0].mmgbsa_n_frames} equilibrated snapshots per complex.
            The estimates support comparisons within this study and do not measure affinity.</p>
        </details>

        <div className="stats" style={{ marginBottom: 14 }}>
          <div className="stat">
            <div className="n" style={{ color: GOOD }}>{d.counts.stable} / {d.counts.total}</div>
            <div className="k">stable in pocket (&le;{guide} Å mean, &le;{peak} Å max)</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: AMBER }}>{d.counts.moderate_drift}</div>
            <div className="k">moderate drift or transient excursion</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: WARN }}>{d.counts.unstable}</div>
            <div className="k">unstable (mean &gt;{upper} Å)</div>
          </div>
          <div className="stat">
            <div className="n">{controls.filter(c => c.stability_tier === 'stable').length} / {controls.length}</div>
            <div className="k">approved controls with stable poses</div>
          </div>
        </div>
        <MdQuadrantPlot protocol={d.protocol}
          compounds={compounds}
          selectedId={selected?.parent_chembl_id}
          onSelect={setSelectedId}
        />

        <div style={{ display: 'flex', flexWrap: 'wrap', gap: 10, alignItems: 'center', justifyContent: 'space-between', marginBottom: 12 }}>
          <div className="tabs" style={{ marginBottom: 0 }}>
            {[
              ['all', `All (${compounds.length})`],
              ...Object.entries(facts.groups).map(([k, rows]) => [k, `${COHORT_LABEL[k]} (${rows.length})`]),
              ['stable', `Stable only (${d.counts.stable})`],
            ].map(([k, label]) => (
              <button
                key={k}
                className={`tab ${cohortFilter === k ? 'active' : ''}`}
                onClick={() => setCohortFilter(k)}
              >
                {label}
              </button>
            ))}
          </div>
          <div style={{ display: 'flex', alignItems: 'center', gap: 6, fontSize: 12 }}>
            <span className="muted">Sort:</span>
            {[
              ['tier_energy', 'Stability + Energy'],
              ['rmsd', 'Tightest RMSD'],
              ['energy', 'Strongest Energy'],
              ['rank', 'Docking Rank'],
            ].map(([k, label]) => (
              <button
                key={k}
                onClick={() => setMdSort(k)}
                style={{
                  border: '1px solid ' + (mdSort === k ? 'var(--accent)' : 'var(--rule-strong)'),
                  background: mdSort === k ? 'var(--accent-soft)' : 'transparent',
                  color: mdSort === k ? 'var(--accent)' : 'var(--ink-soft)',
                  fontWeight: mdSort === k ? 650 : 400,
                  fontSize: 11.5,
                  padding: '3px 9px',
                  borderRadius: 999,
                  cursor: 'pointer',
                }}
              >
                {label}
              </button>
            ))}
          </div>
        </div>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th>Drug</th>
                <th>Group</th>
                <th>Stability</th>
                <th className="num">Movement ({d.protocol.analysis_window_ns.join("–")} ns)</th>
                <th className="num">Binding energy (MM-GBSA)</th>
                <th className="num">Avg H-bonds</th>
                <th>Main pocket contacts</th>
                <th></th>
              </tr>
            </thead>
            <tbody>
              {filtered.map((c) => {
                const tm = TIER_META[c.stability_tier] || { label: c.stability_tier, color: MUTED }
                return (
                  <tr
                    key={c.parent_chembl_id}
                    tabIndex={0} onKeyDown={e => { if (e.key === "Enter") setSelectedId(c.parent_chembl_id) }}
                    onClick={() => setSelectedId(c.parent_chembl_id)}
                    style={{
                      cursor: 'pointer',
                      background: c.cohort === 'secondary_paediatric_sub12' && c.stability_tier === 'stable'
                        ? 'rgba(42, 157, 143, 0.08)'
                        : undefined,
                    }}
                  >
                    <td>
                      <b style={{ color: c.cohort === 'approved_control' ? KNOWN : undefined }}>
                        {c.pref_name}
                      </b>
                      <span className="muted" style={{ fontSize: 11, marginLeft: 5 }}>
                        #{c.consensus_site_rank}
                      </span>
                    </td>
                    <td className="muted" style={{ fontSize: 12 }}>
                      {COHORT_LABEL[c.cohort] || c.cohort}
                    </td>
                    <td>
                      <span style={{ color: tm.color, fontWeight: 600, fontSize: 12 }}>
                        {tm.label}
                      </span>
                    </td>
                    <td className="num mono" style={{ fontSize: 12 }}>
                      {fmt(c.lig_rmsd_10_25ns_mean, 2)} &plusmn; {c.lig_rmsd_10_25ns_sd.toFixed(2)} Å
                    </td>
                    <td className="num mono" style={{ fontSize: 12 }}>
                      {c.mmgbsa_10_25ns_mean_kcal.toFixed(1)} &plusmn; {c.mmgbsa_10_25ns_sd_kcal.toFixed(1)}
                    </td>
                    <td className="num">{c.mean_hbonds_10_25ns.toFixed(2)}</td>
                    <td className="muted" style={{ fontSize: 11.5, maxWidth: 210 }}>
                      {c.persistent_hbonds}
                    </td>
                    <td style={{ fontSize: 11.5, color: 'var(--accent)', fontWeight: 600, whiteSpace: 'nowrap' }}>
                      Details →
                    </td>
                  </tr>
                )
              })}
            </tbody>
          </table>
        </div>

        {selected && (
          <Modal
            title={`${selected.pref_name} · ${d.protocol.production_ns} ns molecular dynamics`}
            subtitle={`${COHORT_LABEL[selected.cohort]} · shortlist #${selected.consensus_site_rank} · docked in ${selected.region} · ${selected.n_total_atoms.toLocaleString()} atoms`}
            onClose={() => setSelectedId(null)}
          >
            <div className="stats" style={{ marginBottom: 14 }}>
              <div className="stat">
                <div className="n" style={{ fontSize: 16, color: TIER_META[selected.stability_tier]?.color || MUTED }}>
                  {TIER_META[selected.stability_tier]?.label}
                </div>
                <div className="k">
                  {fmt(selected.lig_rmsd_10_25ns_mean, 2)} &plusmn; {selected.lig_rmsd_10_25ns_sd.toFixed(2)} Å (max {selected.lig_rmsd_10_25ns_max.toFixed(2)} Å)
                </div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16 }}>
                  {selected.mmgbsa_10_25ns_mean_kcal.toFixed(1)} kcal/mol
                </div>
                <div className="k">
                  equilibrated MM-GBSA (&plusmn;{selected.mmgbsa_10_25ns_sd_kcal.toFixed(1)} SD · LE {fmt(selected.mmgbsa_le_kcal_per_ha, 2)})
                </div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16 }}>
                  {selected.mean_hbonds_10_25ns.toFixed(2)}
                </div>
                <div className="k">average H-bonds per frame ({d.protocol.analysis_window_ns.join("–")} ns)</div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16, color: GOOD }}>
                  {selected.min_dist_cys132_10_25ns_A.toFixed(2)} Å
                </div>
                <div className="k">closest approach to residue 132</div>
              </div>
            </div>

            <RmsdChart protocol={d.protocol} compound={selected} width={640} height={210} />

            <p style={{ fontSize: 12.5, margin: '12px 0 6px' }}>
              <b>Persistent pocket contacts (&ge;10% of {d.protocol.analysis_window_ns.join("–")} ns):</b> {selected.persistent_hbonds}
            </p>
            <p className="muted" style={{ fontSize: 12, margin: 0 }}>
              Solid coloured line: drug movement inside the pocket (the dashed line marks the mean RMSD threshold).
              Faint dashed grey line: overall protein backbone movement ({selected.prot_ca_rmsd_10_25ns_mean.toFixed(2)} Å mean).
              Simulation speed: {selected.ns_per_day.toFixed(0)} ns/day.
            </p>
          </Modal>
        )}

        <Verdict label="Approved controls">
          <p>{controls.map(c => `${c.pref_name} · ${TIER_META[c.stability_tier].label} (${fmt(c.lig_rmsd_10_25ns_mean, 2)} Å)`).join(' / ')}</p>
        </Verdict>
      </div>
    </>
  )
}

export function SafetyPhase1({ facts }) {
  const d = facts.safetyAudit
  if (!d) return null
  const { ema, g14 } = d

  return (
    <>
      <Band hint="cross-checking European (EMA) records and auditing paediatric clinical-trial age groups">
        European (EMA) check &amp; trial age audit
      </Band>
      <div className="card">
        <div className="k-head">Evidence beyond US labels</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Because our primary safety tables use US FDA labels and ClinicalTrials.gov standard age buckets, we ran
          two extra cross-checks: (1) matching all {facts.screen.shortlist} drugs against the <b>European Medicines Agency (EMA)</b>{' '}
          central medicines register ({ema.totalMatched}/{facts.screen.shortlist} matched, {ema.paediatricTextHits} with paediatric
          indication text, resolving {ema.noFdaRescued.length} drugs that had no US FDA label), and (2) auditing{' '}
          <b>{g14.nCompounds} drugs</b> without standard under-18 counts. {g14.rows.length} had additional evidence ({g14.rescuedByCustomBand} recovered countable under-18 bands and{' '}
          {g14.rescuedByContinuousAge} had mean/median participant age below 18 years).
        </p>
        <details className="listing" style={{ margin: '0 0 12px' }}>
          <summary>How the EMA register cross-check &amp; clinical-trial age audit were built</summary>
          <div style={{ fontSize: 12.5, lineHeight: 1.55, marginTop: 8, color: 'var(--ink-soft)' }}>
            <ul style={{ margin: 0, paddingLeft: 18 }}>
              <li>
                <b>European Medicines Agency (EMA) reconciliation:</b> Downloaded the official EMA human medicines
                EPAR table (archived with SHA-256 hash) and matched all {facts.screen.shortlist} shortlisted drugs by active substance / INN
                to capture EU paediatric indications and resolve drugs missing from US FDA labels.
              </li>
              <li>
                <b>Paediatric clinical-trial age audit:</b> ClinicalTrials.gov records that report non-standard custom
                age bands (e.g. &ldquo;2 to 11 years&rdquo;) or continuous mean/median ages are not captured by standard
                under-18 buckets. We parsed every custom band and mean/median age field directly from the archived
                ClinicalTrials.gov JSON for all {g14.nCompounds} affected drugs for the secondary audit.
              </li>
            </ul>
          </div>
        </details>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th>Drug with non-standard trial age reporting</th>
                <th className="num">Under-18 participants (upper bound)</th>
                <th className="num">Lowest mean/median age (y)</th>
                <th>Custom age bands parsed</th>
              </tr>
            </thead>
            <tbody>
              {[...(g14.rows || [])]
                .sort((a, b) => (Number(b.custom_under18_count_upper) || 0) - (Number(a.custom_under18_count_upper) || 0))
                .map((r) => (
                <tr key={r.parent_chembl_id}>
                  <td><b>{r.pref_name}</b></td>
                  <td className="num">{r.custom_under18_count_upper}</td>
                  <td className="num">{r.min_continuous_age_years || '—'}</td>
                  <td className="muted" style={{ fontSize: 12 }}>{r.custom_bands_detail || '—'}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </>
  )
}
