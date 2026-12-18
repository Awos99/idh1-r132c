import { useEffect, useMemo, useState } from 'react'
import { StepConclusion } from '../components/StepFrame.jsx'
import AttritionFunnel from '../components/AttritionFunnel.jsx'
import { ScreeningPhase1 } from '../components/Phase1Panel.jsx'

const KNOWN = 'var(--accent)'    // a drug already approved against this target
const NEG = 'var(--danger)'      // the IDH2-selective near-negative
const PLAIN = '#b9b6ad'    // everything else in the library

const SORTS = {
  consensus: { label: 'consensus', get: r => r.scores.consensus_cs_cv, dir: -1 },
  rank: { label: 'rank', get: (r) => r.rank, dir: 1 },
  cnn_vs: { label: 'CNN_VS', get: (r) => r.scores.cnn_vs, dir: -1 },
  cnn_score: { label: 'CNNscore', get: (r) => r.scores.cnn_score, dir: -1 },
  cnn_affinity: { label: 'CNNaffinity', get: (r) => r.scores.cnn_affinity, dir: -1 },
  vina_kcal: { label: 'Vina', get: (r) => r.scores.vina_kcal, dir: 1 },
  heavy: { label: 'heavy atoms', get: (r) => r.heavy, dir: -1 },
}

/**
 * Score against molecular size, as a scatter.
 *
 * The correlation coefficient is in the table beside this; the plot is here
 * because a number cannot show that CNNaffinity's dependence is a straight
 * line through the whole library while CNN_VS's is a cloud. Drawn as inline
 * SVG: `pgfplots` is not installed on this project's machine and the thesis
 * figures are hand-drawn for the same reason, so the viewer does the same
 * rather than adding a charting dependency for one panel.
 */
function SizeScatter({ rows, score, rho, region, width = 330, height = 210 }) {
  // Room above the frame for the caption. Drawn INSIDE the plot it collided
  // with the data: CNNscore's cloud sits in exactly that corner, and a label
  // over the points hides the shape the panel exists to show.
  const pad = { l: 42, r: 8, t: 22, b: 32 }
  // The y value is this ONE region's score, not the substance's best across
  // all three. The correlation quoted beside it is computed per region, so
  // plotting the pooled best here would draw a different quantity from the
  // one the number describes.
  const pts = rows
    .filter((r) => r.heavy != null && r.perRegion?.[region]?.[score] != null)
    .map((r) => ({ x: r.heavy, y: r.perRegion[region][score], c: r.control }))
  if (!pts.length) return null
  const xs = pts.map((p) => p.x), ys = pts.map((p) => p.y)
  const x0 = 0, x1 = Math.max(...xs)
  // The drawn y range is the 1st to 99th percentile, not the full extent.
  // A handful of poses carry a large POSITIVE Vina affinity, which is a real
  // result (the search never found a favourable minimum for them) but it
  // stretches the axis by a factor of four and flattens the 2,000 points the
  // panel is about. Points outside the range are drawn clamped to the edge
  // and counted in the caption, so none is silently dropped.
  const sorted = [...ys].sort((a, b) => a - b)
  const q = (f) => sorted[Math.min(sorted.length - 1,
    Math.max(0, Math.round(f * (sorted.length - 1))))]
  const y0 = q(0.01), y1 = q(0.99)
  const clipped = ys.filter((v) => v < y0 || v > y1).length
  const sx = (v) => pad.l + ((v - x0) / (x1 - x0 || 1)) * (width - pad.l - pad.r)
  const sy = (v) => height - pad.b - ((Math.min(y1, Math.max(y0, v)) - y0)
    / (y1 - y0 || 1)) * (height - pad.t - pad.b)
  // Controls last, so they are drawn on top of 2,000 grey points rather than
  // under them. A positive control hidden behind the library is not evidence.
  const order = [...pts].sort((a, b) => (a.c ? 1 : 0) - (b.c ? 1 : 0))
  return (
    <svg viewBox={`0 0 ${width} ${height}`} width="100%" style={{ maxWidth: width, display: 'block' }} role="img"
      aria-label={`${score} against heavy atoms, Spearman ${rho}`}>
      <line x1={pad.l} y1={height - pad.b} x2={width - pad.r} y2={height - pad.b}
        stroke="#cbc8bf" />
      <line x1={pad.l} y1={pad.t} x2={pad.l} y2={height - pad.b} stroke="#cbc8bf" />
      {order.map((p, i) => {
        const known = p.c?.role === 'positive'
        const near = p.c?.role === 'near-negative'
        return (
          <circle key={i} cx={sx(p.x)} cy={sy(p.y)}
            r={p.c ? 4 : 1.6}
            fill={known ? KNOWN : near ? NEG : PLAIN}
            fillOpacity={p.c ? 1 : 0.35}
            stroke={p.c ? '#fff' : 'none'} strokeWidth={p.c ? 1 : 0} />
        )
      })}
      {[y0, (y0 + y1) / 2, y1].map((v) => (
        <text key={v} x={pad.l - 6} y={sy(v) + 3} textAnchor="end"
          fontSize="9" fill="#8d8b84">{v.toFixed(1)}</text>
      ))}
      {[0, Math.round(x1 / 2), Math.round(x1)].map((v) => (
        <text key={v} x={sx(v)} y={height - pad.b + 13} textAnchor="middle"
          fontSize="9" fill="#8d8b84">{v}</text>
      ))}
      <text x={(width + pad.l) / 2} y={height - 4} textAnchor="middle"
        fontSize="9.5" fill="#8d8b84">heavy atoms</text>
      <text x={pad.l} y={12} fontSize="10.5" fill="#1c1c1a">
        {SORTS[score]?.label || score} · rho {rho > 0 ? '+' : ''}{rho}
      </text>
      <text x={width - pad.r} y={12} fontSize="9" fill="#8d8b84"
        textAnchor="end">
        {pts.length.toLocaleString()} compounds
        {clipped > 0 ? ` · ${clipped} off-scale` : ''}
      </text>
    </svg>
  )
}
function PoseTable({ rows, limit, showRank, showDepth }) {
  return (
    <table>
      <thead>
        <tr>
          {showRank && <th className="num">#</th>}
          <th className="num">was</th><th>Compound</th>
          <th className="num">Heavy</th><th className="num">Contacts</th>
          <th>Anchor residues</th><th>Site</th>
          {showDepth && <><th className="num">Atoms at 132</th>
            <th className="num">Closest</th></>}
          <th>Pose from</th><th>Consensus</th><th className="num">CNNscore</th>
        </tr>
      </thead>
      <tbody>
        {rows.slice(0, limit).map((r) => {
          const pos = r.control === 'positive'
          const neg = r.control === 'near-negative'
          return (
            <tr key={r.libraryId + r.entry + r.region} style={{
              background: r.control ? 'rgba(31,78,121,0.05)' : undefined,
            }}>
              {showRank && <td className="num">{r.rank}</td>}
              <td className="num muted">{r.was}</td>
              <td style={{
                fontWeight: r.control ? 600 : 400,
                color: pos ? KNOWN : neg ? NEG : undefined,
              }}>
                {r.name}
                {pos && <span className="tag" style={{ marginLeft: 6 }}>approved for IDH1</span>}
                {neg && <span className="tag warn" style={{ marginLeft: 6 }}>IDH2-selective</span>}
              </td>
              <td className="num">{r.heavy ?? '\u2014'}</td>
              <td className="num" style={{ fontWeight: r.contacts < 14 ? 600 : 400 }}>
                {r.contacts}
              </td>
              <td className="mono" style={{ fontSize: 11 }}>
                {r.anchors.map((a, i) => (
                  <span key={a} style={{
                    color: a.endsWith('132') ? NEG : undefined,
                    fontWeight: a.endsWith('132') ? 700 : 400,
                  }}>{i ? ' ' : ''}{a}</span>
                ))}
              </td>
              <td>
                {r.site === 'flagged'
                  ? <span className="tag warn">flagged</span>
                  : <span className="muted" style={{ fontSize: 12 }}>{r.site}</span>}
              </td>
              {showDepth && (
                <>
                  <td className="num" style={{
                    fontWeight: (r.atomsNear132 ?? 0) > 0 ? 600 : 400,
                    color: (r.atomsNear132 ?? 0) === 0 ? '#8d8b84' : NEG,
                  }}>{r.atomsNear132 ?? '\u2014'}</td>
                  <td className="num" style={{
                    color: r.minDist132 > 4.5 ? '#8d8b84' : undefined,
                  }}>{r.minDist132 != null ? `${r.minDist132.toFixed(2)} \u00c5` : '\u2014'}</td>
                </>
              )}
              <td className="mono">{r.entry.toUpperCase()} {r.region}
                <span className="muted"> #{r.poseRank}</span></td>
              <td className="num">{r.scores.consensus_cs_cv?.toFixed(4)}</td>
              <td className="num">{r.scores.cnn_score?.toFixed(4) ?? '\u2014'}</td>
            </tr>
          )
        })}
      </tbody>
    </table>
  )
}

export default function ScreeningStage({ stage, onOpen, ready, facts }) {
  const { sites, plaus } = facts
  const [data, setData] = useState(null)
  const [bias, setBias] = useState(null)
  const [proto, setProto] = useState(null)
  const [failed, setFailed] = useState(false)
  const structures = facts.placement.regions.map(r => ({
    key: r.entry.toLowerCase() + '_' + r.region, label: r.entry + ' ' + r.region,
  }))
  const allosteric = sites.counts.allosteric + sites.counts.flagged
  const [sectionTab, setSectionTab] = useState('overview')
  const [list, setList] = useState('top')
  const [listLimit, setListLimit] = useState(100)
  const [flaggedOnly, setFlaggedOnly] = useState(false)
  const [q, setQ] = useState('')
  const [sort, setSort] = useState('rank')
  const [limit, setLimit] = useState(100)
  const [onlyKnown, setOnlyKnown] = useState(false)

  useEffect(() => {
    fetch('./data/screen/ranking.json').then(r => r.json())
      .then(setData).catch(() => setFailed(true))
    fetch('./data/screen/size_bias.json').then((r) => (r.ok ? r.json() : null))
      .then(setBias).catch(() => setBias(null))
    fetch('./data/screen/protonation.json').then((r) => (r.ok ? r.json() : null))
      .then(setProto).catch(() => setProto(null))
  }, [])

  const rows = useMemo(() => {
    if (!data) return []
    const s = SORTS[sort]
    const needle = q.trim().toLowerCase()
    let out = data.rows
    if (needle) out = out.filter((r) =>
      r.name.toLowerCase().includes(needle) || r.id.toLowerCase().includes(needle))
    if (onlyKnown) out = out.filter((r) => r.control)
    return [...out].sort((a, b) => {
      const av = s.get(a), bv = s.get(b)
      if (av == null) return 1
      if (bv == null) return -1
      return (av - bv) * s.dir
    })
  }, [data, q, sort, onlyKnown])

  if (!data) {
    return (
      <>
        <h1>{stage.title}</h1>
        <p className="lede">{stage.subtitle}</p>
        <p>{failed ? 'Ranking export unavailable. Check screen/ranking.json.' : 'Loading ranking…'}</p>
      </>
    )
  }

  const shown = list === 'thin'
      ? [...sites.thin].sort((a, b) => a.was - b.was)
      : flaggedOnly
        ? sites.rows.filter((r) => r.site === 'flagged')
        : sites.rows
  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

      <div className="tabs" style={{ marginBottom: 18 }}>
        {[
          ['overview', '1 · Screening funnel'],
          ['shortlist', '2 · Shortlist and wild type'],
          ['diagnostics', '3 · Ranking and diagnostics'],
        ].map(([k, label]) => (
          <button
            key={k}
            className={`tab ${sectionTab === k ? 'active' : ''}`}
            onClick={() => setSectionTab(k)}
          >
            {label}
          </button>
        ))}
      </div>

      {sectionTab === 'overview' && <>
        <AttritionFunnel title="From docked parents to the review pool"
          subtitle="Counts refer to distinct drugs. Bar lengths use a logarithmic scale."
          steps={[
            {label:'Docked parents', n:data.count, reason: `${data.runs.toLocaleString()} runs across eligible forms and regions`},
            {label:'Examined in depth', n:plaus.depth, dropped:data.count-plaus.depth, reason:'outside the consensus review depth'},
            {label:'Valid geometry', n:plaus.survivors, dropped:plaus.depth-plaus.survivors, reason:'no pose passed PoseBusters'},
            {label:'Allosteric contact', n:allosteric, dropped:plaus.survivors-allosteric, reason:'outside the required site'},
            {label:`At least ${sites.floor} residue contacts`, n:sites.pool, dropped:allosteric-sites.pool, reason:'below the contact floor'},
            {label:'Paediatric review pool', n:sites.rows.length, dropped:sites.pool-sites.rows.length, reason:'outside the review budget', highlight:true},
          ]} />
        <p>The equal-weight CNNscore and CNN_VS percentile consensus orders the screen.
          The shortlist is an unordered pool. Proximity to residue 132 flags {sites.flaggedInTop}
          {' '}shortlisted poses for scrutiny without excluding them.</p>
        <h2>Controls after filtering</h2>
        <table><thead><tr><th>Compound</th><th>Role</th><th>Site rank</th><th>Site</th></tr></thead>
          <tbody>{Object.entries(sites.controls).map(([name,c]) => <tr key={name}>
            <td>{name}</td><td>{c.role}</td><td>{c.siteRank}</td><td>{c.site}</td>
          </tr>)}</tbody></table>
        <details className="listing"><summary>Pose quality and site diagnostics</summary>
          <p>PoseBusters checked {plaus.posesChecked} poses. {plaus.lostBestPose} drugs lost their top pose.
            {' '}{plaus.removedCompounds.map(c => c.name).join(', ')} had no passing pose.</p>
          <p>{sites.counts.catalytic} catalytic and {sites.counts.other} other placements failed the site rule.
             Across all flagged poses, {sites.flagDepth.flaggedBySingleAtom} had a single atom near residue 132.</p>
          <table><thead><tr><th>Failed check</th><th>Poses</th></tr></thead>
            <tbody>{Object.entries(plaus.rejectionsByCheck).map(([k,n]) =>
              <tr key={k}><td>{k.replaceAll('_',' ')}</td><td>{n}</td></tr>)}</tbody></table>
        </details>
      </>}
      {sectionTab === 'diagnostics' && <>
      <details className="listing"><summary>Which structures contributed the shortlisted poses?</summary>
        <table><thead><tr><th>Region</th><th>Shortlisted</th><th>Flagged</th></tr></thead>
          <tbody>{structures.map(s => {
            const selected = sites.rows.filter(r => r.entry + '_' + r.region === s.key)
            return <tr key={s.key}><td>{s.label}</td><td>{selected.length}</td>
              <td>{selected.filter(r => r.site === 'flagged').length}</td></tr>
          })}</tbody></table>
        <p>These are the winning poses of a pooled screen. The receptor giving the best score
          does not by itself establish variant selectivity.</p>
      </details>
      <details className="listing"><summary>Size bias and charge sensitivity</summary>
      {bias && (
        <>
          <h2>Does the score just measure size?</h2>
          <p>
            A docking score is a sum over interacting atoms, so a bigger
            molecule has more terms to add and tends to score better whether or
            not it binds better. If that dependence is strong then the ranking
            above is a list of the largest drugs that fit in the box, and the
            question has to be settled before the list is believed.
          </p>
          <div style={{ display: 'flex', flexWrap: 'wrap', gap: 14, margin: '12px 0' }}>
            {['cnn_affinity', 'cnn_vs', 'cnn_score', 'vina_kcal'].map((s) => {
              const cell = bias.regions?.[structures[0].key]?.[s]?.n_heavy_atoms
              return (
                <div className="card" key={s} style={{ padding: 8 }}>
                  <SizeScatter rows={data.rows} score={s} region={structures[0].key}
                    rho={cell?.spearman_signed ?? 'unavailable'} />
                </div>
              )
            })}
          </div>
          <p className="muted" style={{ fontSize: 12 }}>
            One point per substance, {structures[0].label}. Blue is a drug approved
            against IDH1 R132, red the IDH2-selective near-negative, grey the
            rest of the library. Rho is Spearman, signed so that positive always
            means <i>bigger scores better</i>.
          </p>
          <table style={{ marginTop: 10 }}>
            <thead>
              <tr>
                <th>Score</th>
                {structures.map((s) => <th className="num" key={s.key}>{s.label}</th>)}
                <th className="num">Top group median heavy</th>
                <th className="num">From largest decile</th>
              </tr>
            </thead>
            <tbody>
              {['cnn_affinity', 'vina_kcal', 'cnn_score', 'cnn_vs'].map((s) => {
                const t = bias.top100?.byScore?.[s]
                return (
                  <tr key={s}>
                    <td className="mono">{s}</td>
                    {structures.map((st) => {
                      const c = bias.regions?.[st.key]?.[s]?.n_heavy_atoms
                      const v = c?.spearman_signed
                      return (
                        <td className="num" key={st.key} style={{
                          fontWeight: Math.abs(v ?? 0) > 0.6 ? 700 : 400,
                          color: Math.abs(v ?? 0) > 0.6 ? NEG : undefined,
                        }}>
                          {v == null ? '—' : (v > 0 ? '+' : '') + v.toFixed(2)}
                        </td>
                      )
                    })}
                    <td className="num">{t ? t.medianHeavy.toFixed(0) : '—'}</td>
                    <td className="num" style={{
                      color: t && t.fractionTopDecile > 0.3 ? NEG : undefined,
                    }}>
                      {t ? `${(100 * t.fractionTopDecile).toFixed(0)}%` : '—'}
                    </td>
                  </tr>
                )
              })}
            </tbody>
          </table>
          <p className="muted" style={{ fontSize: 12 }}>
            Counted over runs rather than over substances, so a compound
            docked into three regions counts three times: the library as
            docked has a median of{' '}
            {bias.top100?.libraryMedianHeavy?.toFixed(0)} heavy atoms and its
            largest decile starts at {bias.top100?.topDecileThreshold?.toFixed(0)}.
          </p>
        </>
      )}

      {proto && <p>Earlier {proto.rankedBy} sensitivity analysis restricted to predominant charge states:
        Spearman ρ = {proto.spearman}, raw overlap {proto.topOverlap}/{proto.keep}.
        This is a separate scoring analysis from the final consensus.</p>}
      </details>
      <h2>Unfiltered ranking</h2>
      <p>
        All {data.count.toLocaleString()} substances, ordered by{' '}
        <span className="mono">{data.rankedBy}</span>, with{' '}
        <span className="mono">{data.secondary}</span> reported beside it.
        Sort by a score or search for a drug
        by name to find where it sits. <b>Regions</b> is how many of the three
        search regions the compound was small enough to be docked into, so a 1
        there means the score rests on a single structure.
      </p>
      <input className="search" placeholder="Search a drug by name or ChEMBL id…"
        value={q} onChange={(e) => setQ(e.target.value)} />
      <div className="toggles" style={{ marginBottom: 10 }}>
        {Object.entries(SORTS).map(([k, s]) => (
          <button key={k} className={`tab ${sort === k ? 'active' : ''}`}
            onClick={() => setSort(k)}>{s.label}</button>
        ))}
        <button className={`tab ${onlyKnown ? 'active' : ''}`}
          onClick={() => setOnlyKnown((v) => !v)}>known drugs only</button>
      </div>
      <p className="hits">
        {rows.length.toLocaleString()} shown
        {q || onlyKnown ? ` of ${data.count.toLocaleString()}` : ''}
        {rows.length > limit ? `, first ${limit.toLocaleString()} drawn` : ''}
      </p>
      <table>
        <thead>
          <tr>
            <th className="num">#</th><th>Compound</th>
            <th className="num">Heavy</th>
            <th className="num">Consensus</th><th className="num">CNN_VS</th><th className="num">CNNscore</th>
            <th className="num">CNNaff</th><th className="num">Vina</th>
            <th>Best in</th><th className="num">Regions</th>
          </tr>
        </thead>
        <tbody>
          {rows.slice(0, limit).map((r) => {
            const pos = r.control?.role === 'positive'
            const neg = r.control?.role === 'near-negative'
            return (
              <tr key={r.id} style={{
                background: r.control ? 'rgba(31,78,121,0.05)' : undefined,
              }}>
                <td className="num">{r.rank}</td>
                <td style={{
                  fontWeight: r.control ? 600 : 400,
                  color: pos ? KNOWN : neg ? NEG : undefined,
                }}>
                  {r.name}
                  {pos && <span className="tag" style={{ marginLeft: 6 }}>approved for IDH1</span>}
                  {neg && <span className="tag warn" style={{ marginLeft: 6 }}>IDH2-selective</span>}
                </td>
                <td className="num">{r.heavy ?? '—'}</td>
                <td className="num">{r.scores.consensus_cs_cv?.toFixed(4)}</td>
                <td className="num">{r.scores.cnn_vs?.toFixed(2) ?? '—'}</td>
              <td className="num">{r.scores.cnn_score?.toFixed(3) ?? '—'}</td>
                <td className="num">{r.scores.cnn_affinity?.toFixed(2) ?? '—'}</td>
                <td className="num">{r.scores.vina_kcal?.toFixed(2) ?? '—'}</td>
                <td className="mono">{r.bestEntry.toUpperCase()} {r.bestRegion}</td>
                <td className="num" style={{ color: r.nRegions < 3 ? NEG : undefined }}>
                  {r.nRegions}
                </td>
              </tr>
            )
          })}
        </tbody>
      </table>
      {rows.length > limit && (
        <button className="tab" style={{ marginTop: 10 }}
          onClick={() => setLimit((n) => n + 400)}>
          show 400 more
        </button>
      )}
        </>
      }

      {sectionTab === 'shortlist' && <>
          <ScreeningPhase1 facts={facts} />
          <h2>Shortlist and excluded low-contact poses</h2>
          <p>
            One list, drawn from the {sites.checked} compounds with a pose that
            survived plausibility checking, with the compounds held back by the
            contact floor shown separately. A pose that is allosteric <i>and</i>{' '}
            reaches residue 132 stays in the ranking carrying a <b>flagged</b>{' '}
            mark so its rank and residue-132 depth are both visible.{' '}
            <b>was</b> is the compound&rsquo;s place in the unfiltered ranking
            above, so the gap between the two columns shows what the filters did
            to it.
          </p>
          <div className="toggles" style={{ marginBottom: 10 }}>
            {[['top', `the top ${sites.rows.length}`],
              ['thin', `below the contact floor (${sites.thin.length})`]]
              .map(([k, lbl]) => (
                <button key={k} className={`tab ${list === k ? 'active' : ''}`}
                  onClick={() => { setList(k); setListLimit(100) }}>{lbl}</button>
              ))}
            {list === 'top' && (
              <button className={`tab ${flaggedOnly ? 'active' : ''}`}
                onClick={() => setFlaggedOnly((v) => !v)}>
                only the flagged ({sites.flaggedInTop})
              </button>
            )}
          </div>
          <p className="hits">
            {list === 'top' && `Ordered by consensus among compounds that are physically valid, allosteric, and make at least ${sites.floor} residue contacts. ${sites.flaggedInTop} of them also reach residue 132 and are flagged. Across all checked poses, ${sites.flaggedTotal} carry the flag.`}
            {list === 'thin' && `Passed the site rule on fewer than ${sites.floor} residue contacts. Held back, listed in full, not deleted.`}
          </p>
          <PoseTable rows={shown} limit={listLimit}
            showRank={list === 'top'} showDepth />
          {shown.length > listLimit && (
            <button className="tab" style={{ marginTop: 10 }}
              onClick={() => setListLimit((n) => n + 100)}>show more</button>
          )}

      </>}
      <StepConclusion headline={`All ${sites.rows.length} shortlisted drugs entered the evidence review.`}
        next={{step:'06', slug:'safety', title:'Paediatric evidence', ready:ready.has('safety')}} onOpen={onOpen} />
    </>
  )
}
