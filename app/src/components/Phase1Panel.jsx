import { useEffect, useState } from 'react'
import { Band } from './StepFrame.jsx'
import Verdict from './Verdict.jsx'
import AttritionFunnel from './AttritionFunnel.jsx'
import Modal from './Modal.jsx'

const KNOWN = '#1F4E79'
const GOOD = '#2A9D8F'
const AMBER = '#B26A00'
const WARN = '#C62828'
const MUTED = '#8c897f'

const TIER_META = {
  stable: { label: 'Stable', color: GOOD },
  moderate_drift: { label: 'Moderate drift', color: AMBER },
  unstable: { label: 'Unstable', color: WARN },
}

const COHORT_LABEL = {
  approved_control: 'Approved control',
  primary_blind_go2: 'Top oral candidate',
  secondary_paediatric_sub12: 'Paediatric <12 y',
}

function useJson(path) {
  const [data, setData] = useState(null)
  useEffect(() => {
    let alive = true
    fetch(path)
      .then((r) => (r.ok ? r.json() : null))
      .then((d) => { if (alive) setData(d) })
      .catch(() => {})
    return () => { alive = false }
  }, [path])
  return data
}

/**
 * Simple inline SVG chart of ligand movement (RMSD, in Å) over 0–25 ns.
 * Drawn without external chart libraries to match the rest of the viewer.
 */
function RmsdChart({ compound, width = 620, height = 185 }) {
  const pts = compound?.timeseries || []
  if (!pts.length) return null
  const pad = { l: 44, r: 16, t: 18, b: 30 }
  const maxY = Math.max(4.0, Math.ceil(Math.max(...pts.map((p) => p.lig_rmsd)) + 0.5))
  const sx = (t) => pad.l + (t / 25.0) * (width - pad.l - pad.r)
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
      aria-label={`25 ns movement curve for ${compound.pref_name}`}
    >
      {/* Equilibrated 10–25 ns measurement window */}
      <rect
        x={sx(10)}
        y={pad.t}
        width={sx(25) - sx(10)}
        height={height - pad.t - pad.b}
        fill={GOOD}
        fillOpacity={0.07}
      />
      <text x={sx(17.5)} y={pad.t + 11} textAnchor="middle" fontSize="9.5" fill={GOOD}>
        equilibrated window (10–25 ns)
      </text>

      {/* 2.5 Å stability guide line */}
      <line
        x1={pad.l}
        y1={sy(2.5)}
        x2={width - pad.r}
        y2={sy(2.5)}
        stroke={AMBER}
        strokeDasharray="4 3"
        strokeWidth="1"
      />
      <text x={width - pad.r - 2} y={sy(2.5) - 4} textAnchor="end" fontSize="9" fill={AMBER}>
        2.5 Å stability guide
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
      {[0, 5, 10, 15, 20, 25].map((t) => (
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
  vs_library_decoys: {
    label: '1 · vs. 496 Approved Drugs (Primary)',
    explain: '50 real IDH1-R132C inhibitors hidden inside 496 size-matched approved drugs from our screening library — directly mimics our real drug-repurposing task.',
  },
  vs_all_negatives: {
    label: '2 · vs. All 571 Negatives (Combined)',
    explain: 'The same 50 real inhibitors hidden inside all 571 negatives combined (the 496 approved-drug decoys plus the 75 lab-proven inactives).',
  },
  vs_measured_inactives: {
    label: '3 · vs. 75 Lab-Proven Inactives',
    explain: 'The hardest chemistry test: 50 real inhibitors (≤200 nM) vs. 75 compounds experimentally tested in a lab against mutant IDH1 and confirmed inactive (≥10 µM).',
  },
}

const DELIV_LABELS = {
  systemic_approved: 'Systemic oral/IV',
  topical_only: 'Topical only',
  withdrawn: 'Withdrawn',
  route_unrecorded: 'Route unrecorded',
}

export function ValidationPhase1() {
  const d = useJson('/data/validation/phase1.json')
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
      <Band hint="testing our scoring method on 50 unseen real IDH1-R132C inhibitors">
        Independent accuracy benchmark
      </Band>
      <div className="card">
        <div className="k-head">Which scoring method best separates 50 real IDH1-R132C inhibitors from inactive drugs?</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          To avoid judging our scoring method only on the three approved drugs, we built an independent test set
          of <b>{enr.activesR132C} diverse experimental IDH1-R132C inhibitors</b> (from ChEMBL, all &le;200 nM)
          mixed with <b>{enr.measuredInactives} known inactive compounds</b> and{' '}
          <b>{enr.matchedLibraryDecoys} size-matched approved drugs</b>.
          Rows below are <b>ranked best to worst</b> by early enrichment (<b>BEDROC20</b>) — how reliably real
          inhibitors rise to the very top of the list.
        </p>

        <details className="listing" style={{ margin: '0 0 14px' }}>
          <summary>How we built this 625-compound benchmark dataset (from ChEMBL 37)</summary>
          <div style={{ fontSize: 12.5, lineHeight: 1.55, marginTop: 8, color: 'var(--ink-soft)' }}>
            <p style={{ margin: '0 0 6px' }}>
              <b>Source:</b> All <b>13,790</b> published human IDH1 (<code>CHEMBL2007625</code>) IC50/Ki
              bioactivity records were downloaded from <b>ChEMBL 37</b> and archived with SHA-256 hashes.
            </p>
            <ul style={{ margin: '0 0 6px', paddingLeft: 18 }}>
              <li>
                <b>50 Real IDH1-R132C Actives:</b> Exact IC50/Ki &le; 200 nM in R132C assays, excluding the
                3 approved drugs (strictly unseen controls) and diversity-clustered (Morgan ECFP4 Tanimoto &lt; 0.45)
                so no single chemical series is double-counted.
              </li>
              <li>
                <b>75 Lab-Proven Inactives:</b> Experimentally tested in mutant-IDH1 assays with IC50/Ki &ge; 10 &micro;M,
                never active (&le; 5 &micro;M) in any other mutant-IDH1 assay, structurally distinct from all actives
                (Tanimoto &lt; 0.50) and diversity-clustered (&lt; 0.45).
              </li>
              <li>
                <b>496 Matched Approved-Drug Decoys:</b> Up to 10 per active drawn from our screened approved-drug
                library (excluding any ChEMBL IDH1 record, Tanimoto &lt; 0.35 to actives), matched on molecular weight,
                cLogP, H-bond donors/acceptors, rotatable bonds, and formal charge.
              </li>
            </ul>
            <p style={{ margin: 0 }}>
              <b>Identical 3D preparation &amp; docking:</b> Every active and inactive was standardised to its largest
              organic fragment (MW 180–650 Da), protonated at cytosolic pH 7.1 (Dimorphite-DL), 3D-embedded
              (RDKit ETKDGv3 + MMFF94), and docked with GNINA across the exact same 3 pockets (<code>6io0_A</code>,{' '}
              <code>6u4j_A</code>, <code>8t7o_X</code>).
            </p>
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
                    <td className="num">{Number(m.roc_auc).toFixed(3)}</td>
                  </tr>
                )
              })}
            </tbody>
          </table>
        </div>

        <Verdict label="What this benchmark proved" figures={[
          { n: '10.9× – 12.4×', k: 'better than random in the top 1% (consensus)' },
          { n: '0.520', k: 'highest early-enrichment BEDROC20 vs. matched drugs' },
          { n: '0.00×', k: 'top-1% lift for classical Vina alone' },
        ]}>
          <p>
            Combining two complementary neural-network scores in a 50/50 rank consensus (<b>Consensus: CNNscore + CNN_VS</b>)
            ranked #1 on early enrichment against matched approved drugs (BEDROC20 = 0.520, EF 1% = 10.92×;
            12.42× combined), while classical Vina found zero real actives in the top 1%. We therefore promoted
            this validated consensus score as the official ranking across the entire screen.
          </p>
        </Verdict>
      </div>

      <Band hint="checking how sensitive the ranking is to random starting seeds">
        Repeatability check (3 random seeds × 450 runs)
      </Band>
      <div className="card">
        <div className="k-head">Why we treat the top 100 as a candidate pool, not a strict 1-to-100 ladder</div>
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

        <div className="tbl-wrap" style={{ marginBottom: 14 }}>
          <table className="tbl">
            <thead>
              <tr>
                <th>Pipeline step</th>
                <th>Sampling / seeds</th>
                <th>Role in the study</th>
              </tr>
            </thead>
            <tbody>
              <tr className="highlight">
                <td><b>Repeatability check (this card)</b></td>
                <td><b>3 independent random seeds</b> (50 drugs × 3 pockets = 450 runs)</td>
                <td>Quantifies Monte Carlo search noise on GNINA docking</td>
              </tr>
              <tr>
                <td><b>Steered Boltz-2 AI check (Step 05)</b></td>
                <td><b>5 stochastic diffusion samples</b> per complex (23 drugs)</td>
                <td>Tests AI structural agreement across 5 independent draws</td>
              </tr>
              <tr>
                <td>Full 2,066-drug docking screen (Step 05)</td>
                <td className="muted">1 fixed seed per run (15,190 runs)</td>
                <td className="muted">Reproducible baseline; 3× seeds would require 45,570 runs</td>
              </tr>
              <tr>
                <td>25 ns water MD simulations (Step 05)</td>
                <td className="muted">1 trajectory × 25 ns per drug (22 drugs)</td>
                <td className="muted">Single-replica stability filter; portable 25 ns checkpoints saved</td>
              </tr>
              <tr>
                <td>3D library build &amp; ChEMBL benchmark</td>
                <td className="muted">1 fixed seed per molecule / run</td>
                <td className="muted">Deterministic, hash-verified build and enrichment test</td>
              </tr>
            </tbody>
          </table>
        </div>

        <Verdict kind="limit" label="What this means for reading our shortlist">
          <p>
            Being #12 vs. #18 in docking is within random search noise. That is why we never pick a single &ldquo;#1
            winner&rdquo; from docking alone — instead, we carry the full <b>top 100 as an unordered candidate pool</b>{' '}
            and test our 22 focus drugs with independent 25 ns water simulations (MD).
          </p>
        </Verdict>
      </div>
    </>
  )
}

export function ScreeningPhase1() {
  const d = useJson('/data/screen/phase1.json')
  if (!d) return null
  const { consensus: c, orthogonal: o, wtCounterdock: wt } = d

  return (
    <>
      <Band hint="how the validated consensus score refined the shortlist and checked healthy-enzyme selectivity">
        Consensus re-ranking &amp; selectivity check
      </Band>

      <div className="card" style={{ marginBottom: 16 }}>
        <div className="k-head">Top 20 under the ChEMBL-validated consensus score (CNNscore + CNN_VS)</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Applying the benchmark-winning consensus score across all {c.nTotal.toLocaleString()} screened drugs
          replaced {c.top100Swapped} of the original top 100, dropping weak-affinity topical antifungals and lifting
          stronger oral drugs with directional pocket contacts.
        </p>
        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th className="num">New #</th>
                <th className="num">Old #</th>
                <th>Drug</th>
                <th className="num">Consensus</th>
                <th className="num">CNNscore</th>
                <th className="num">Vina (kcal/mol)</th>
                <th>Route / status</th>
              </tr>
            </thead>
            <tbody>
              {c.top25.slice(0, 20).map((r) => (
                <tr key={r.parent_chembl_id}>
                  <td className="num"><b>{r.consensus_rank}</b></td>
                  <td className="num muted">{r.old_cnn_rank}</td>
                  <td>
                    {r.pref_name}
                    {r.control_role && <span className="tag" style={{ marginLeft: 6 }}>{r.control_role}</span>}
                  </td>
                  <td className="num">{Number(r.consensus_score).toFixed(4)}</td>
                  <td className="num">{Number(r.cnn_score).toFixed(4)}</td>
                  <td className="num">{Number(r.vina_kcal).toFixed(2)}</td>
                  <td><span className="muted" style={{ fontSize: 12 }}>{DELIV_LABELS[r.deliverability_tier] || r.deliverability_tier || '—'}</span></td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      <div className="card">
        <div className="k-head">Do these drugs spare the healthy (wild-type) IDH1 enzyme?</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          A safe drug should block mutant IDH1 without shutting down the normal, healthy IDH1 enzyme in healthy cells.
          We counter-docked our shortlisted drugs into the closed wild-type IDH1 crystal structure (<code>1T0L</code>):
          across {wt.nAssessed} tested drugs, the healthy pocket was strongly disfavoured (median score drop{' '}
          <b>&Delta;CNN = +{wt.medianDeltaCnn.toFixed(3)}</b>, steric penalty <b>&Delta;Vina = +{wt.medianDeltaVina.toFixed(1)} kcal/mol</b>).
          All three approved mutant-IDH1 drugs are sterically rejected by the healthy enzyme (positive Vina energy):
        </p>

        <div className="stats" style={{ marginBottom: 12 }}>
          <div className="stat">
            <div className="n" style={{ color: GOOD }}>{o.deliverability.systemic_approved ?? 0}</div>
            <div className="k">systemic approved drugs in top 100</div>
          </div>
          <div className="stat">
            <div className="n">{o.deliverability.topical_only ?? 0}</div>
            <div className="k">topical-only (cream/drops)</div>
          </div>
          <div className="stat">
            <div className="n">{o.deliverability.withdrawn ?? 0}</div>
            <div className="k">withdrawn from market</div>
          </div>
          <div className="stat">
            <div className="n">{o.painsCount}</div>
            <div className="k">reactive / assay-interference alerts (PAINS)</div>
          </div>
        </div>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th>Approved IDH1 drug</th>
                <th className="num">Mutant CNN</th>
                <th className="num">Healthy WT CNN</th>
                <th className="num">Mutant Vina</th>
                <th className="num">Healthy WT Vina (clash)</th>
              </tr>
            </thead>
            <tbody>
              {wt.controls.map((r) => (
                <tr key={r.parent_chembl_id}>
                  <td><b>{r.pref_name}</b></td>
                  <td className="num">{Number(r.mut_cnn_score).toFixed(3)}</td>
                  <td className="num muted">{Number(r.wt_cnn_score).toFixed(3)}</td>
                  <td className="num">{Number(r.mut_vina_kcal).toFixed(2)}</td>
                  <td className="num" style={{ color: GOOD, fontWeight: 600 }}>+{Number(r.wt_vina_kcal).toFixed(2)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </>
  )
}

export function ScreeningBoltzSteered() {
  const d = useJson('/data/screen/phase2_boltz.json')
  const [expanded, setExpanded] = useState(false)
  if (!d) return null
  const shown = expanded ? d.rows : d.rows.slice(0, 10)

  return (
    <>
      <Band hint="second opinion from an AI structure-prediction model on our 22-drug focus cohort">
        Independent AI check (Boltz-2 co-folding)
      </Band>
      <div className="card">
        <div className="k-head">Does an AI folding model agree when guided to the same allosteric sub-pocket?</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          We took a locked, objective <b>22-drug cohort</b> (3 approved controls, the top 15 clean oral candidates,
          and the 4 paediatric &lt;12 y chronic-daily drugs) plus enasidenib, and asked <b>Boltz-2</b> (an independent
          AI structure-prediction model) to fold the mutant R132C dimer directly around each drug inside its matching
          sub-pocket.
        </p>

        <details className="listing" style={{ margin: '0 0 14px' }}>
          <summary>How the 22-drug focus cohort &amp; matched-subpocket Boltz-2 protocol were built</summary>
          <div style={{ fontSize: 12.5, lineHeight: 1.55, marginTop: 8, color: 'var(--ink-soft)' }}>
            <ul style={{ margin: 0, paddingLeft: 18 }}>
              <li>
                <b>Objective 22-drug cohort (locked before GPU runs):</b> 3 approved mutant-IDH1 controls
                (olutasidenib, ivosidenib, vorasidenib) + the top 15 blind oral consensus candidates (non-withdrawn,
                non-depot ester, 0 PAINS alerts, &ge;1 H-bond, chosen strictly blind to paediatric safety) + the 4
                paediatric &lt;12 y chronic-daily drugs without a black-box warning (amlodipine, ezetimibe,
                valacyclovir, famotidine), plus IDH2-selective comparator enasidenib (23 total).
              </li>
              <li>
                <b>Matched sub-pocket steering:</b> Run on the R132C dimer sequence (5 diffusion samples, 6.0 Å pocket
                constraint) using <code>6io0.cif</code> + <code>A119/A124/A267/B277/B280</code> for the 14 Arg119-subpocket
                drugs, and <code>8t7o.cif</code> + <code>A124/A267/B124/B267</code> for the 9 central-axis drugs.
              </li>
              <li>
                <b>Geometry relaxation:</b> Raw Boltz-2 poses were relaxed with 300 steps of local OpenMM energy
                minimisation (Amber14 + OpenFF 2.2.1/NAGL + GBn2, 1.0 nm mobile radius), raising PoseBusters validity
                from 7/23 to 23/23 with only 0.23–0.63 Å ligand shift.
              </li>
            </ul>
          </div>
        </details>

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
            <div className="n" style={{ color: AMBER }}>#23 / 23</div>
            <div className="k">ivosidenib rank (missed by AI even when steered)</div>
          </div>
        </div>

        <div className="tbl-wrap">
          <table className="tbl">
            <thead>
              <tr>
                <th className="num">AI #</th>
                <th>Drug</th>
                <th>Group</th>
                <th>Sub-pocket</th>
                <th className="num">AI binder prob.</th>
                <th>Geometry (relaxed)</th>
              </tr>
            </thead>
            <tbody>
              {shown.map((r) => (
                <tr key={r.pref_name}>
                  <td className="num">{r.steered_boltz_rank}</td>
                  <td><b>{r.pref_name}</b></td>
                  <td className="muted" style={{ fontSize: 12 }}>{COHORT_LABEL[r.cohort] || r.cohort}</td>
                  <td><code style={{ fontSize: 11 }}>{r.steered_pocket || '6io0_A'}</code></td>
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

        <Verdict kind="limit" label="Why AI co-folding was not enough on its own">
          <p>
            Even when steered into its own crystal pocket (<code>8T7O</code>), Boltz-2 scored the FDA-approved
            drug <b>ivosidenib</b> dead last (<code>p = 0.035</code>). That proves a single-point AI score cannot
            be trusted as a final gate — which is why we next tested all 22 complexes with full physics-based
            Molecular Dynamics in water.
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
function MdQuadrantPlot({ compounds, selectedId, onSelect, width = 620, height = 240 }) {
  if (!compounds?.length) return null
  const pad = { l: 54, r: 22, t: 22, b: 36 }
  const maxX = Math.max(5.5, Math.ceil(Math.max(...compounds.map((c) => c.lig_rmsd_10_25ns_mean)) + 0.5))
  const minY = Math.floor(Math.min(...compounds.map((c) => c.mmgbsa_10_25ns_mean_kcal)) / 5) * 5 - 3
  const maxY = -15
  const sx = (x) => pad.l + (x / maxX) * (width - pad.l - pad.r)
  // Stronger (more negative) binding energy at the TOP so "up-left = best"
  const sy = (y) => pad.t + ((y - minY) / (maxY - minY || 1)) * (height - pad.t - pad.b)

  const highlightNames = new Set([
    'OLUTASIDENIB', 'IVOSIDENIB', 'BOSUTINIB', 'ERTUGLIFLOZIN',
    'PANTOPRAZOLE', 'AMLODIPINE', 'VALACYCLOVIR', 'PRIMAQUINE', 'FAMOTIDINE',
  ])

  return (
    <div style={{ margin: '10px 0 14px' }}>
      <div style={{ fontSize: 12, fontWeight: 600, marginBottom: 4 }}>
        Overview of all 22 drugs: stability vs. binding strength (click any dot to inspect its motion curve)
      </div>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        width="100%"
        style={{ maxWidth: width, display: 'block', background: 'var(--paper)', borderRadius: 8, border: '1px solid var(--rule)' }}
        role="img"
        aria-label="Scatter plot of 25 ns ligand movement versus equilibrated binding energy for all 22 drugs"
      >
        {/* Sweet spot (top-left: RMSD <= 2.5 Å and MM-GBSA <= -30 kcal/mol) */}
        <rect
          x={pad.l}
          y={pad.t}
          width={sx(2.5) - pad.l}
          height={sy(-30) - pad.t}
          fill={GOOD}
          fillOpacity={0.08}
        />
        <text x={pad.l + 6} y={pad.t + 13} fontSize="9.5" fontWeight="600" fill={GOOD}>
          Sweet spot: stable &amp; tightly bound
        </text>

        {/* Unstable zone (>4.0 Å) */}
        <rect
          x={sx(4.0)}
          y={pad.t}
          width={width - pad.r - sx(4.0)}
          height={height - pad.t - pad.b}
          fill={WARN}
          fillOpacity={0.06}
        />
        <text x={width - pad.r - 4} y={pad.t + 13} textAnchor="end" fontSize="9.5" fill={WARN}>
          Unstable (&gt;4 Å)
        </text>

        {/* Stability cutoff line at 2.5 Å */}
        <line x1={sx(2.5)} y1={pad.t} x2={sx(2.5)} y2={height - pad.b} stroke={AMBER} strokeDasharray="4 3" strokeWidth="1" />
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
        {[0, 1, 2, 2.5, 4, 6, 8].filter((v) => v <= maxX).map((v) => (
          <text key={v} x={sx(v)} y={height - pad.b + 13} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
            {v} Å
          </text>
        ))}

        {/* Axis titles */}
        <text x={(width + pad.l) / 2} y={height - 4} textAnchor="middle" fontSize="9.5" fill="#8d8b84">
          Average drug movement in water (RMSD, 10–25 ns) — further left is more stable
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
                : TIER_META[c.stability_tier]?.color || GOOD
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
              {(isSel || highlightNames.has(c.pref_name)) && (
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
        <span><b style={{ color: KNOWN }}>●</b> Approved control (3)</span>
        <span><b style={{ color: GOOD }}>●</b> Top oral candidate (15)</span>
        <span><b style={{ color: AMBER }}>●</b> Paediatric &lt;12 y chronic-daily (4)</span>
      </div>
    </div>
  )
}

export function ScreeningMDProduction() {
  const d = useJson('/data/screen/phase2_md.json')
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
      <Band hint="testing whether each drug stays locked in the pocket when the protein moves in warm salty water">
        Physics simulation in water: 25 ns Molecular Dynamics (22 drugs)
      </Band>

      <div className="card">
        <div className="k-head">Docking is a frozen snapshot — Molecular Dynamics tests whether the drug actually stays put</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 14px' }}>
          We placed each of our <b>{d.counts.total} focus drugs</b> inside the full mutant IDH1 dimer surrounded by
          explicit water and physiological salt (~165,000–191,000 atoms at 300 K) and simulated real atomic motion
          for <b>25 nanoseconds</b> (OpenMM, Amber14 + OpenFF 2.2.1).
          We measured how far the drug moved from its docked pose (<b>RMSD</b>, where <b>&le;2.5 Å</b> means locked in
          place), how strongly it interacted over the stable 10–25 ns window (<b>MM-GBSA binding energy</b>, more
          negative = tighter), and which pocket amino acids held onto it via hydrogen bonds.
          Click any drug below to inspect its 0–25 ns motion curve.
        </p>

        <details className="listing" style={{ margin: '0 0 14px' }}>
          <summary>Full 25 ns explicit-solvent MD &amp; trajectory MM-GBSA protocol</summary>
          <div style={{ fontSize: 12.5, lineHeight: 1.55, marginTop: 8, color: 'var(--ink-soft)' }}>
            <ul style={{ margin: 0, paddingLeft: 18 }}>
              <li>
                <b>System preparation:</b> Each of the 22 locked drugs started from its winning GNINA pose in its
                matching receptor dimer (<code>6u4j_A</code>, <code>6io0_A</code>, or <code>8t7o_X</code>), parameterised
                with Amber14 (protein, pH 7.1) + OpenFF 2.2.1 with NAGL AM1-BCC charges (ligand), and solvated in a
                TIP3P-FB explicit water box (1.0 nm padding, 0.15 M NaCl; 162,779–191,295 total atoms).
              </li>
              <li>
                <b>Equilibration &amp; 25 ns production (OpenMM 8.6 CUDA, 8× RTX 4090):</b> 2,000-step energy minimisation
                &rarr; 100 ps NVT warmup (2 fs, 300 K, 5 kcal/mol/Å² heavy-atom restraints) &rarr; 400 ps NPT
                equilibration (4 fs HMR, 300 K / 1 bar, 1 kcal/mol/Å²) &rarr; 25.0 ns unrestrained NPT production
                (4 fs HMR, PME 1.0 nm cutoff, mixed precision; 500 solute frames saved every 50 ps, plus portable{' '}
                <code>system.xml.gz</code> and <code>state_25ns.xml.gz</code> checkpoints for optional 50 ns continuation).
              </li>
              <li>
                <b>Analysis &amp; pre-specified tiers (10–25 ns equilibrated window):</b> Connected molecular fragments
                were unwrapped across periodic boundaries and aligned on pocket C&alpha; atoms (&le;8 Å). Pre-specified
                stability rules: <b>Stable</b> (&le;2.5 Å mean &amp; &le;3.5 Å max), <b>Moderate drift</b> (&le;4.0 Å),
                <b>Unstable</b> (&gt;4.0 Å). Binding energy was averaged over 30 equilibrated snapshots (every 500 ps)
                via single-trajectory GBn2 MM-GBSA (1.6 nm cutoff).
              </li>
            </ul>
          </div>
        </details>

        <div className="stats" style={{ marginBottom: 14 }}>
          <div className="stat">
            <div className="n" style={{ color: GOOD }}>{d.counts.stable} / {d.counts.total}</div>
            <div className="k">stable in pocket (&le;2.5 Å mean, &le;3.5 Å max)</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: AMBER }}>{d.counts.moderate_drift}</div>
            <div className="k">moderate drift (2.5–4.0 Å)</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: WARN }}>{d.counts.unstable}</div>
            <div className="k">unstable (&gt;4.0 Å — false positives caught)</div>
          </div>
          <div className="stat">
            <div className="n" style={{ color: KNOWN }}>2 / 2</div>
            <div className="k">major controls stable (olutasidenib 1.28 Å, ivosidenib 2.12 Å)</div>
          </div>
        </div>

        <AttritionFunnel
          title="25 ns Molecular Dynamics funnel (22 simulated → 15 stable)"
          steps={[
            {
              label: 'Simulated in explicit water (25 ns)',
              note: '3 approved controls + 15 top clean oral + 4 paediatric <12 y',
              n: d.counts.total,
              reason: 'locked focus cohort (all 22 completed, 0 crashes)',
            },
            {
              label: 'Retained inside pocket (≤4.0 Å)',
              note: 'Did not eject or reorient far from docked pose',
              n: d.counts.stable + d.counts.moderate_drift,
              dropped: d.counts.unstable,
              reason: 'unstable >4.0 Å (primaquine 7.30 Å, famotidine 4.82 Å)',
            },
            {
              label: 'Tightly locked & stable (≤2.5 Å mean, ≤3.5 Å max)',
              note: 'Includes olutasidenib, ivosidenib, ertugliflozin, bosutinib, pantoprazole, amlodipine, valacyclovir',
              n: d.counts.stable,
              dropped: d.counts.moderate_drift,
              reason: 'moderate drift 2.5–4.0 Å (ritonavir, acetophenazine, halofantrine, ezetimibe, vorasidenib)',
              highlight: true,
            },
          ]}
        />

        <MdQuadrantPlot
          compounds={compounds}
          selectedId={selected?.parent_chembl_id}
          onSelect={setSelectedId}
        />

        <div style={{ display: 'flex', flexWrap: 'wrap', gap: 10, alignItems: 'center', justifyContent: 'space-between', marginBottom: 12 }}>
          <div className="tabs" style={{ marginBottom: 0 }}>
            {[
              ['all', `All (${compounds.length})`],
              ['approved_control', 'Controls (3)'],
              ['primary_blind_go2', 'Top oral (15)'],
              ['secondary_paediatric_sub12', 'Paediatric <12 y (4)'],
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
                <th className="num">Movement (10–25 ns)</th>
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
                      {c.lig_rmsd_10_25ns_mean.toFixed(2)} &plusmn; {c.lig_rmsd_10_25ns_sd.toFixed(2)} Å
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
            title={`${selected.pref_name} — 25 ns Molecular Dynamics`}
            subtitle={`${COHORT_LABEL[selected.cohort]} · shortlist #${selected.consensus_site_rank} · docked in ${selected.region} · ${selected.n_total_atoms.toLocaleString()} atoms`}
            onClose={() => setSelectedId(null)}
          >
            <div className="stats" style={{ marginBottom: 14 }}>
              <div className="stat">
                <div className="n" style={{ fontSize: 16, color: TIER_META[selected.stability_tier]?.color || MUTED }}>
                  {TIER_META[selected.stability_tier]?.label}
                </div>
                <div className="k">
                  {selected.lig_rmsd_10_25ns_mean.toFixed(2)} &plusmn; {selected.lig_rmsd_10_25ns_sd.toFixed(2)} Å (max {selected.lig_rmsd_10_25ns_max.toFixed(2)} Å)
                </div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16 }}>
                  {selected.mmgbsa_10_25ns_mean_kcal.toFixed(1)} kcal/mol
                </div>
                <div className="k">
                  equilibrated MM-GBSA (&plusmn;{selected.mmgbsa_10_25ns_sd_kcal.toFixed(1)} SD · LE {selected.mmgbsa_le_kcal_per_ha.toFixed(2)})
                </div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16 }}>
                  {selected.mean_hbonds_10_25ns.toFixed(2)}
                </div>
                <div className="k">average H-bonds per frame (10–25 ns)</div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 16, color: GOOD }}>
                  {selected.min_dist_cys132_10_25ns_A.toFixed(2)} Å
                </div>
                <div className="k">closest approach to Cys132 (allosteric)</div>
              </div>
            </div>

            <RmsdChart compound={selected} width={640} height={210} />

            <p style={{ fontSize: 12.5, margin: '12px 0 6px' }}>
              <b>Persistent pocket contacts (&ge;10% of 10–25 ns):</b> {selected.persistent_hbonds}
            </p>
            <p className="muted" style={{ fontSize: 12, margin: 0 }}>
              Solid coloured line: drug movement inside the pocket (below the 2.5 Å dashed line = stably locked).
              Faint dashed grey line: overall protein backbone movement ({selected.prot_ca_rmsd_10_25ns_mean.toFixed(2)} Å mean).
              Simulation speed: {selected.ns_per_day.toFixed(0)} ns/day on RTX 4090; portable 25 ns continuation checkpoint archived.
            </p>
          </Modal>
        )}

        <Verdict label="What 25 ns Molecular Dynamics proved">
          <p>
            <b>1. Physics rescued ivosidenib where AI failed:</b> both major FDA-approved drugs stayed stably bound —{' '}
            <b>olutasidenib</b> at 1.28 Å (−45.6 kcal/mol, 100% H-bonds to Arg109 and Ile128) and{' '}
            <b>ivosidenib</b> at 2.12 Å (−47.6 kcal/mol, bridging Gln277/Asn271 across the dimer interface).
          </p>
          <p>
            <b>2. Clear winners and caught false positives:</b> 11 of 15 top blind oral candidates stayed locked in
            the pocket — led by <b>ertugliflozin</b> (1.14 Å, tightest in the entire cohort), <b>bosutinib</b>{' '}
            (1.74 Å, −59.8 kcal/mol), <b>pantoprazole</b> (1.47 Å, −36.9 kcal/mol, 3.1 H-bonds),{' '}
            <b>pioglitazone</b> (2.26 Å, −44.2 kcal/mol, LE 1.77), <b>vandetanib</b> (1.70 Å, −41.9 kcal/mol), and{' '}
            <b>sitagliptin</b> (2.15 Å, −41.1 kcal/mol) — while <b>primaquine</b> (7.30 Å) and <b>famotidine</b>{' '}
            (4.82 Å) drifted away from their docked poses and were cleanly flagged as unstable.
          </p>
          <p>
            <b>3. Paediatric &lt;12 y chronic-daily survivors:</b> two of the four chronic-daily paediatric drugs —{' '}
            <b>amlodipine</b> (2.26 Å, −37.7 kcal/mol, approved from age 6) and <b>valacyclovir</b> (2.17 Å,
            −30.7 kcal/mol, 4.15 persistent H-bonds, approved from age 2) — remained cleanly stable through 25 ns.
            Full simulation checkpoints are archived locally so any subset can be seamlessly extended to 50 ns.
          </p>
        </Verdict>
      </div>
    </>
  )
}

export function SafetyPhase1() {
  const d = useJson('/data/safety/phase1.json')
  if (!d) return null
  const { ema, g14 } = d

  return (
    <>
      <Band hint="cross-checking European (EMA) records and auditing paediatric clinical-trial age groups">
        European (EMA) check &amp; trial age audit
      </Band>
      <div className="card">
        <div className="k-head">Checking beyond US FDA labels so no paediatric evidence is missed</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Because our primary safety tables use US FDA labels and ClinicalTrials.gov standard age buckets, we ran
          two extra cross-checks: (1) matching all 100 drugs against the <b>European Medicines Agency (EMA)</b>{' '}
          central medicines register ({ema.totalMatched}/100 matched, {ema.paediatricTextHits} with paediatric
          indication text, resolving {ema.noFdaRescued.length} drugs that had no US FDA label), and (2) auditing{' '}
          <b>{g14.nCompounds} drugs</b> whose paediatric clinical trials reported custom age bands or mean/median ages
          rather than standard &lt;18 counts ({g14.rescuedByCustomBand} recovered countable under-18 bands and{' '}
          {g14.rescuedByContinuousAge} had mean/median participant age below 18 years).
        </p>
        <details className="listing" style={{ margin: '0 0 12px' }}>
          <summary>How the EMA register cross-check &amp; clinical-trial age audit were built</summary>
          <div style={{ fontSize: 12.5, lineHeight: 1.55, marginTop: 8, color: 'var(--ink-soft)' }}>
            <ul style={{ margin: 0, paddingLeft: 18 }}>
              <li>
                <b>European Medicines Agency (EMA) reconciliation:</b> Downloaded the official EMA human medicines
                EPAR table (archived with SHA-256 hash) and matched all 100 shortlisted drugs by active substance / INN
                to capture EU paediatric indications and resolve drugs missing from US FDA labels.
              </li>
              <li>
                <b>Paediatric clinical-trial age audit:</b> ClinicalTrials.gov records that report non-standard custom
                age bands (e.g. &ldquo;2 to 11 years&rdquo;) or continuous mean/median ages are not captured by standard
                under-18 buckets. We parsed every custom band and mean/median age field directly from the archived
                ClinicalTrials.gov JSON for all {g14.nCompounds} affected drugs so no paediatric trial evidence is missed.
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
