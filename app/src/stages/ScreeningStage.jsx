import { useEffect, useMemo, useState } from 'react'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'
import { ScreeningPhase1 } from '../components/Phase1Panel.jsx'

const KNOWN = '#1F4E79'    // a drug already approved against this target
const NEG = '#C62828'      // the IDH2-selective near-negative
const PLAIN = '#b9b6ad'    // everything else in the library

// The three structures, in the order the receptor stage numbers them, with
// the one fact a reader needs about each in order to read a row: which
// variant it carries. 6IO0 is the only R132C entry, which is why the pooled
// ranking cannot be the end of the analysis.
const STRUCTURES = [
  { key: '6io0_A', label: '6IO0 A', variant: 'R132C', note: 'the only R132C entry' },
  { key: '6u4j_A', label: '6U4J A', variant: 'R132H', note: 'olutasidenib co-crystal' },
  { key: '8t7o_X', label: '8T7O X', variant: 'R132H', note: 'ivosidenib co-crystal' },
]

const SORTS = {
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

/**
 * What the step did, in order, each line carrying its own answer.
 *
 * This page runs eight analyses and the earlier version simply began with
 * the first one, so a reader had to get to the bottom before learning that
 * the 2,066-row table near the top is a baseline rather than the result.
 * The roadmap exists so the arc is readable in ten seconds and so no section
 * can be mistaken for the conclusion.
 */
function Roadmap({ steps }) {
  return (
    <ol className="roadmap">
      {steps.map((s, i) => (
        <li key={s.q}>
          <span className="rq">{s.q}</span>
          <span className="ra">{s.a}</span>
        </li>
      ))}
    </ol>
  )
}

/**
 * The funnel from the ranked library down to the shortlist.
 *
 * Drawn rather than tabulated because the shape is the argument: the two
 * filters that were argued over longest, the site rule and the contact floor,
 * are the two shortest drops, and a table of the same six numbers hides that.
 * Each bar carries what the step REMOVED on its right, so no stage can be
 * read as a result without its cost.
 */
function Funnel({ steps, width = 660, scaleFrom = 1 }) {
  const rowH = 30, lab = 152
  const barMax = width - lab - 200
  // TWO SCALES, with the break drawn and labelled. On one linear scale the
  // whole library is five times the next bar and the five filter steps, which
  // are what this figure is for, come out visually identical. Rows above the
  // break are the pool and are drawn full width; rows from the break down are
  // scaled to the first of them, so the drops can actually be compared.
  const base = steps[scaleFrom].n
  return (
    <svg viewBox={`0 0 ${width} ${steps.length * rowH + 12}`} width="100%" style={{ maxWidth: width, display: 'block' }} role="img"
      aria-label={`funnel from ${steps[0].n} to ${steps[steps.length - 1].n}`}>
      {steps.map((s, i) => {
        const scaled = i >= scaleFrom
        const w = scaled ? Math.max(2, (s.n / base) * barMax) : barMax
        const y = i * rowH + 4
        const last = i === steps.length - 1
        return (
          <g key={s.label}>
            <text x={0} y={y + 14} fontSize="11" fill="#1c1c1a">{s.label}</text>
            <rect x={lab} y={y + 4} width={w} height={13}
              fill={s.keep ? KNOWN : PLAIN}
              fillOpacity={s.keep ? 0.85 : scaled ? 0.45 : 0.2} />
            {!scaled && (
              <g>
                <line x1={lab + barMax - 14} y1={y + 2} x2={lab + barMax - 20}
                  y2={y + 19} stroke="#fff" strokeWidth="2.5" />
                <line x1={lab + barMax - 8} y1={y + 2} x2={lab + barMax - 14}
                  y2={y + 19} stroke="#fff" strokeWidth="2.5" />
              </g>
            )}
            <text x={lab + w + 6} y={y + 15} fontSize="11.5" fill="#1c1c1a"
              fontWeight={last ? 700 : 400}>{s.n.toLocaleString()}</text>
            {s.removed != null && (
              <text x={width} y={y + 15} fontSize="10" fill={NEG} textAnchor="end">
                &minus;{s.removed.toLocaleString()} {s.why}
              </text>
            )}
          </g>
        )
      })}
      <text x={lab} y={scaleFrom * rowH + 1} fontSize="8.5" fill="#8d8b84">
        scale break: bars below are drawn against {base.toLocaleString()}, not
        {' '}{steps[0].n.toLocaleString()}
      </text>
    </svg>
  )
}

/**
 * The top 100, or the compounds the contact floor held back.
 *
 * `was` is kept beside the final rank in both, because a compound's movement
 * between the unfiltered order and this one is the only way to see what the
 * filters did to an individual row.
 *
 * The residue-132 columns are shown for every row rather than only the
 * flagged ones. A flagged compound now sits in the list beside unflagged
 * ones, so the reader has to be able to see that the flag is a matter of
 * degree, two atoms at 3.6 A against none at 5.8 A in the crystal ligands,
 * and not a different kind of result.
 */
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
          <th>Pose from</th><th className="num">CNNscore</th>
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
              <td className="num">{r.scores.cnn_score?.toFixed(4) ?? '\u2014'}</td>
            </tr>
          )
        })}
      </tbody>
    </table>
  )
}

export default function ScreeningStage({ stage, onOpen, ready, facts }) {
  const [data, setData] = useState(null)
  const [bias, setBias] = useState(null)
  const [plaus, setPlaus] = useState(null)
  const [sites, setSites] = useState(null)
  const [proto, setProto] = useState(null)
  const [boltz, setBoltz] = useState(null)
  const [sectionTab, setSectionTab] = useState('overview')
  const [list, setList] = useState('top')
  const [listLimit, setListLimit] = useState(100)
  const [flaggedOnly, setFlaggedOnly] = useState(false)
  const [q, setQ] = useState('')
  const [sort, setSort] = useState('rank')
  const [limit, setLimit] = useState(100)
  const [onlyKnown, setOnlyKnown] = useState(false)

  useEffect(() => {
    fetch('/data/screen/ranking.json').then((r) => (r.ok ? r.json() : null))
      .then(setData).catch(() => setData(null))
    fetch('/data/screen/size_bias.json').then((r) => (r.ok ? r.json() : null))
      .then(setBias).catch(() => setBias(null))
    fetch('/data/screen/shortlist.json').then((r) => (r.ok ? r.json() : null))
      .then(setPlaus).catch(() => setPlaus(null))
    fetch('/data/screen/sites.json').then((r) => (r.ok ? r.json() : null))
      .then(setSites).catch(() => setSites(null))
    fetch('/data/screen/protonation.json').then((r) => (r.ok ? r.json() : null))
      .then(setProto).catch(() => setProto(null))
    fetch('/data/screen/boltz.json').then((r) => (r.ok ? r.json() : null))
      .then(setBoltz).catch(() => setBoltz(null))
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
        <div className="card"><p className="muted" style={{ margin: 0 }}>
          No ranking exported yet. Run <span className="mono">pipeline/04_screening/06_rank.py</span>.
        </p></div>
      </>
    )
  }

  const ctl = data.controls || {}
  const positives = Object.entries(ctl)
    .filter(([, c]) => c.role === 'positive')
    .sort((a, b) => a[1].rank - b[1].rank)
  const independent = positives.filter(([, c]) => !c.recall)
  const siteRankOf = (name) => sites?.controls?.[name]?.siteRank ?? ctl[name]?.rank ?? '—'

  // Which of the three post-filter lists is on screen, and the per-structure
  // split of the shortlist. The split is computed here rather than exported
  // because it is the one number the last commit flagged as unanswered, and
  // it has to move if any filter upstream of it changes.
  // Both lists are shown in the order of the unfiltered ranking. The top 100
  // already arrives that way; the below-the-floor list does not, and an
  // unsorted list of 31 compounds reads as though its order meant something.
  const shown = sites
    ? (list === 'thin'
      ? [...sites.thin].sort((a, b) => a.was - b.was)
      : flaggedOnly
        ? sites.rows.filter((r) => r.site === 'flagged')
        : sites.rows)
    : []
  // The size correlation, read from the export in the SAME unit as the table
  // in section 2 (per region, sign-corrected so positive always means bigger
  // scores better). Typing a number into the prose is how the two units got
  // mixed up once already: the pooled per-substance figure is a different
  // quantity from the per-region one and must not be quoted as if it were.
  const rhoRange = (score) => {
    const vs = STRUCTURES
      .map((s) => bias?.regions?.[s.key]?.[score]?.n_heavy_atoms?.spearman_signed)
      .filter((v) => v != null)
    if (!vs.length) return null
    const f = (v) => (v > 0 ? '+' : '') + v.toFixed(2)
    const lo = Math.min(...vs), hi = Math.max(...vs)
    return f(lo) === f(hi) ? f(lo) : `${f(lo)} to ${f(hi)}`
  }

  const byEntry = sites
    ? Object.entries(sites.rows.reduce((t, r) => (
      { ...t, [r.entry]: (t[r.entry] || 0) + 1 }), {}))
      .sort((a, b) => b[1] - a[1])
    : []

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

      <div className="tabs" style={{ marginBottom: 18 }}>
        {[
          ['overview', '1 · Overview & Funnel'],
          ['shortlist', '2 · Shortlist & WT Selectivity (Top 100)'],
          ['diagnostics', '3 · Raw Baseline & Diagnostics (2,066)'],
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

      {sectionTab === 'shortlist' && <ScreeningPhase1 />}

      {sectionTab === 'overview' && (
        <>
      <Band hint="the seven questions this stage answers, ending at the 100-drug shortlist">
        What this step did
      </Band>
      <Roadmap steps={[
        { q: '1 · Which scoring method should rank the drugs?',
          a: 'A 50/50 consensus of CNNscore and CNN_VS, chosen on Step 04’s independent benchmark of 50 real IDH1-R132C inhibitors (12.4× better than random in the top 1%; pure Vina was 0.0×).' },
        { q: '2 · Does the score just reward bigger molecules?',
          a: bias
            ? `CNNaffinity does (rho ${rhoRange('cnn_affinity')}), so we do not use it raw. CNNscore slightly favours smaller drugs (rho ${rhoRange('cnn_score')}), balanced here by combining it with CNN_VS.`
            : 'not yet measured' },
        { q: '3 · What does the raw ranking look like?',
          a: data
            ? `All ${data.count.toLocaleString()} approved drugs pooled across three crystal structures. This is the starting baseline before quality filters.`
            : '' },
        { q: '4 · Are the predicted 3D poses chemically valid?',
          a: plaus
            ? `PoseBusters checked bond lengths, rings and atomic clashes on the top ${plaus.depth}: ${plaus.survivors} passed and ${plaus.removed} were removed.`
            : 'not yet run' },
        { q: '5 · Do they sit in the allosteric off-switch pocket?',
          a: sites
            ? `${sites.qualifyBy.of} sit in the allosteric pocket (${sites.counts.flagged} also brush residue 132 and are flagged); a ${sites.floor}-contact floor removed ${sites.removedByFloor} tiny, weakly-bound molecules.`
            : 'not yet run' },
        { q: '6 · Do they spare the healthy (wild-type) enzyme?',
          a: 'Counter-docking into closed wild-type IDH1 (1T0L) shows strong mutant selectivity (+14.9 kcal/mol steric penalty in the healthy pocket).' },
        { q: '7 · Output passed to Step 06 (Child safety):',
          a: sites
            ? `A shortlist pool of ${sites.rows.length} drugs (including olutasidenib #${siteRankOf('OLUTASIDENIB')}, ivosidenib #${siteRankOf('IVOSIDENIB')}, vorasidenib #${siteRankOf('VORASIDENIB')}). All ${sites.rows.length} enter Step 06 independently of docking rank.`
            : 'not yet decided' },
      ]} />

      {sites && (
        <>
          <div className="card" style={{ padding: 12, margin: '14px 0 6px' }}>
            <Funnel steps={[
              { label: 'substances ranked', n: data.count },
              { label: 'examined in depth', n: plaus?.depth ?? 400,
                removed: data.count - (plaus?.depth ?? 400), why: 'below the cut' },
              { label: 'pose is possible', n: sites.checked,
                removed: (plaus?.depth ?? 400) - sites.checked, why: 'PoseBusters' },
              { label: 'allosteric (incl. flagged)', n: sites.qualifyBy.of,
                removed: sites.checked - sites.qualifyBy.of,
                why: 'wrong site' },
              { label: `clears ${sites.floor} contacts`, n: sites.pool,
                removed: sites.removedByFloor, why: 'too few contacts' },
              { label: `the top ${sites.rows.length}`, n: sites.rows.length,
                keep: true, removed: sites.pool - sites.rows.length,
                why: `below rank ${sites.rows.length}` },
            ]} />
          </div>
          <p className="muted" style={{ fontSize: 12, marginBottom: 18 }}>
            Every bar carries what that step removed, so no stage can be read
            without its cost. Steps 4 and 5 below are the two middle drops;
            they are the ones that were argued over, and each is reported with
            what it cost in known inhibitors.
          </p>
        </>
      )}

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: data.runs.toLocaleString(), k: 'docking runs returned' },
        { n: data.records.toLocaleString(), k: 'records docked' },
        { n: data.count.toLocaleString(), k: 'substances ranked' },
        { n: '3', k: 'structures, pooled' },
        { n: '9', k: 'poses kept per run' },
      ]}>
        <p>
          Every approved drug in the library was docked into each of the three
          search regions it fitted, nine poses per run. A substance enters the
          library once per protonation state and stereoisomer, so the ranking
          takes each substance's best form and its best structure, which is
          what makes 15,190 runs into {data.count.toLocaleString()} rows.
        </p>
        <p>
          Nothing has been filtered. No pose plausibility check, no site
          restriction, no size correction. This is the raw order the scores
          produce, and it is the baseline every later step has to beat.
        </p>
      </Inputs>
        </>
      )}

      {sectionTab === 'diagnostics' && (
        <>
      <Band hint="the measurement, then what it bounds">Analysis</Band>

      <h2>1 &middot; Which score should order the list?</h2>
      <p>
        The library contains three approved mutant-IDH1 inhibitors
        (olutasidenib, ivosidenib and vorasidenib) plus one IDH2-selective
        comparator (enasidenib). They are the only compounds here with
        documented mutant-IDH1 activity, so they are the first thing to inspect
        when comparing scoring functions.
      </p>
      <table style={{ marginBottom: 14 }}>
        <thead>
          <tr>
            <th>Drug</th><th>Target</th><th className="num">Rank</th>
            <th className="num">Top</th><th>Best in</th>
            {STRUCTURES.map((s) => (
              <th className="num" key={s.key}>{s.label}</th>
            ))}
            <th></th>
          </tr>
        </thead>
        <tbody>
          {Object.entries(ctl)
            .sort((a, b) => a[1].rank - b[1].rank)
            .map(([name, c]) => {
              const row = data.rows.find((r) => r.name.toUpperCase() === name)
              const pos = c.role === 'positive'
              return (
                <tr key={name}>
                  <td style={{ color: pos ? KNOWN : NEG, fontWeight: 600 }}>
                    {name}
                  </td>
                  <td className="muted">{c.target}</td>
                  <td className="num"><b>{c.rank.toLocaleString()}</b></td>
                  <td className="num">{c.percentile}%</td>
                  <td className="mono">{c.bestEntry.toUpperCase()} {c.bestRegion}</td>
                  {STRUCTURES.map((s) => {
                    const v = row?.perRegion?.[s.key]?.[data.rankedBy]
                    const own = c.own_structure === s.key.split('_')[0]
                    return (
                      <td className="num" key={s.key}
                        style={{ color: own ? NEG : undefined }}
                        title={own ? 'its own co-crystal: recall, not prediction' : undefined}>
                        {v == null ? '—' : v.toFixed(2)}{own ? '*' : ''}
                      </td>
                    )
                  })}
                  <td>
                    {pos ? <span className="tag">positive</span>
                      : <span className="tag warn">near-negative</span>}
                  </td>
                </tr>
              )
            })}
        </tbody>
      </table>
      <p className="muted" style={{ fontSize: 12 }}>
        * the drug's own co-crystal. Ranked by {data.rankedBy}; higher is
        better. Enasidenib is IDH2-selective and serves as a <b>weak</b>{' '}
        control, not a true negative: it does inhibit mutant IDH1, at 48 to
        78&nbsp;&micro;M against 0.1 to 0.3&nbsp;&micro;M for its own target,
        so roughly 150 to 500 fold weaker (and those figures are measured on
        R132H, not R132C). The expectation is that it ranks below the three
        IDH1 drugs, not that it ranks last. Because the approved-drug library
        itself contains only this weak comparator, Step 04 built an independent
        ChEMBL benchmark of 50 IDH1-R132C actives against 75 lab-proven inactives
        and 496 matched approved-drug decoys to select the ranking score.
      </p>

      <Verdict label="What the controls say" figures={[
        ...positives.map(([n, c]) => ({
          n: `#${c.rank}`, k: n.toLowerCase(),
        })),
        { n: `#${ctl.ENASIDENIB?.rank ?? '—'}`, k: 'enasidenib (IDH2-selective)' },
      ]}>
        <p>
          {positives.map(([n, c]) => `${n.toLowerCase()} (#${c.rank})`).join(', ')}{' '}
          all rank at the head of {data.count.toLocaleString()} substances, and
          the IDH2-selective weak control (enasidenib, #{ctl.ENASIDENIB?.rank ?? '—'})
          sits well below them.
        </p>
      </Verdict>

      <Verdict kind="limit" label="And why that is weaker than it looks">
        <p>
          Both of those best scores come from the drug's <b>own co-crystal
          structure</b>: olutasidenib's from 6U4J, ivosidenib's from 8T7O.
          The side chains in those structures are already arranged around that
          exact molecule, so the search only had to find a pose the receptor
          was shaped to accept. That is recall, not prediction.
        </p>
        <p>
          Read the per-structure columns instead and the picture changes.
          In 6IO0, the <b>only R132C structure in the set</b> and so the one
          that actually carries the mutation this work targets, olutasidenib
          scores {data.rows.find((r) => r.name.toUpperCase() === 'OLUTASIDENIB')
            ?.perRegion?.['6io0_A']?.[data.rankedBy]?.toFixed(2) ?? '—'} against{' '}
          {data.rows.find((r) => r.name.toUpperCase() === 'OLUTASIDENIB')
            ?.perRegion?.['6u4j_A']?.[data.rankedBy]?.toFixed(2) ?? '—'} in its own.
          {independent.length > 0 && (
            <> The one clean control is <b>{independent[0][0].toLowerCase()}</b>,
            which has no structure in this set: it lands at rank{' '}
            {independent[0][1].rank.toLocaleString()} ({independent[0][1].percentile}%).</>
          )}
        </p>
      </Verdict>


      {bias && (
        <>
          <h2>2 &middot; Does the score just measure size?</h2>
          <p>
            A docking score is a sum over interacting atoms, so a bigger
            molecule has more terms to add and tends to score better whether or
            not it binds better. If that dependence is strong then the ranking
            above is a list of the largest drugs that fit in the box, and the
            question has to be settled before the list is believed.
          </p>
          <div style={{ display: 'flex', flexWrap: 'wrap', gap: 14, margin: '12px 0' }}>
            {['cnn_affinity', 'cnn_vs', 'cnn_score', 'vina_kcal'].map((s) => {
              const cell = bias.regions?.['6io0_A']?.[s]?.n_heavy_atoms
              return (
                <div className="card" key={s} style={{ padding: 8 }}>
                  <SizeScatter rows={data.rows} score={s} region="6io0_A"
                    rho={cell?.spearman_signed ?? 0} />
                </div>
              )
            })}
          </div>
          <p className="muted" style={{ fontSize: 12 }}>
            One point per substance, 6IO0 region A. Blue is a drug approved
            against IDH1 R132, red the IDH2-selective near-negative, grey the
            rest of the library. Rho is Spearman, signed so that positive always
            means <i>bigger scores better</i>.
          </p>
          <table style={{ marginTop: 10 }}>
            <thead>
              <tr>
                <th>Score</th>
                {STRUCTURES.map((s) => <th className="num" key={s.key}>{s.label}</th>)}
                <th className="num">Top 100 median heavy</th>
                <th className="num">From largest decile</th>
              </tr>
            </thead>
            <tbody>
              {['cnn_affinity', 'vina_kcal', 'cnn_score', 'cnn_vs'].map((s) => {
                const t = bias.top100?.byScore?.[s]
                return (
                  <tr key={s}>
                    <td className="mono">{s}</td>
                    {STRUCTURES.map((st) => {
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
            Per substance the median is 24, which is the figure the ranking
            table is judged against.
            A ranking that ignored size would draw 10% of its top 100 from that
            decile.
          </p>

          <Verdict label="Which score the list is ordered by, and why"
            figures={[
              { n: '+0.78 to +0.84', k: 'CNNaffinity against heavy atoms' },
              { n: '85%', k: 'of its top 100 from the largest decile' },
              { n: '0.1% vs 7.7%', k: 'clean control against near-negative, CNNscore' },
            ]}>
            <p>
              <b>CNNaffinity is close to a molecular-size detector</b> and is
              not usable raw: rho +0.78 to +0.84 against heavy-atom count in
              all three structures, a top 100 with a median of 51 heavy atoms
              against the library&rsquo;s{' '}
              {bias.top100?.libraryMedianHeavy?.toFixed(0)}, and 85% of that
              top 100 drawn from the largest tenth of the library. Vina is not
              usable either: it puts the one clean positive control below the
              IDH2-selective weak control, and at the 26th percentile of the
              library.
            </p>
            <p>
              That leaves <span className="mono">CNNscore</span> and{' '}
              <span className="mono">CNN_VS</span>. Rather than choosing one
              solely on the three approved controls, Step 04&rsquo;s independent
              ChEMBL benchmark of 50 R132C actives proved that a{' '}
              <b>50/50 rank consensus of CNNscore and CNN_VS</b>{' '}
              (<span className="mono">consensus_cs_cv</span>) achieves the
              highest early enrichment (BEDROC20 = 0.520, EF 1% = 10.92× to
              12.42×) while balancing CNNscore&rsquo;s small-molecule bias
              against CNN_VS&rsquo;s size neutrality.
            </p>
            <p>
              The deciding measurement excludes every drug docked into its own
              co-crystal. On what is left, CNNscore puts the one clean positive
              control at the <b>0.1st percentile</b> against the
              near-negative&rsquo;s 7.7th; CNN_VS makes the same comparison
              1.2% against 2.2%, a gap too small to build a shortlist on. And
              ivosidenib, which stage 01 measured at 7.78 and 8.80 &Aring; from
              Arg119 and so does <i>not</i> bind the A sub-pocket, is ranked
              low there by CNNscore and in the top 1% by CNN_VS. The second is
              a false positive on a compound whose real site is known.
            </p>
          </Verdict>

          <Verdict kind="limit" label="What that choice costs">
            <p>
              <b>CNNscore is biased towards small compounds</b>, rho{' '}
              {rhoRange('cnn_score') ?? '−0.35 to −0.54'}, which is the one
              measure CNN_VS wins. In the unfiltered baseline this pulls very
              small molecules (such as chloroform, 4 heavy atoms, and
              dimercaprol, 6) into the top ranks; the site rule and contact
              floor in step 5 remove them.
            </p>
            <p>
              <b>It also saturates.</b> It is a bounded pose-classification
              probability, and the top 100 spans only 0.9956 to 0.9434, with 33
              values in the top 200 shared by more than one compound. No weight
              should be put on one rank against its neighbour near the top.
            </p>
            <p>
              Correcting for size explicitly was tried on all four scores and
              made things worse. Ligand efficiency, the conventional fix, pulls
              the top 100 down to a median of 5 heavy atoms and drops the best
              positive control past rank 600 every time. The bias is therefore
              reported rather than corrected.
            </p>
          </Verdict>
        </>
      )}

      <h2>3 &middot; The unfiltered ranking, which is the baseline</h2>
      <p>
        All {data.count.toLocaleString()} substances, ordered by{' '}
        <span className="mono">{data.rankedBy}</span>, with{' '}
        <span className="mono">{data.secondary}</span> reported beside it.
        Sort by any score to see how far the four disagree; search for a drug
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
            <th className="num">CNN_VS</th><th className="num">CNNscore</th>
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
      )}

      {sectionTab === 'shortlist' && plaus && (
        <>
          <h2>4 &middot; Is the pose physically possible?</h2>
          <p>
            Every score on this page was computed on a geometry, and nothing in
            the search guarantees that geometry is chemically possible. A ring
            can come back buckled, a bond stretched, two atoms left sitting
            inside one another, or the whole ligand pushed into the protein.
            Those poses still get scored, and a high score on an impossible
            pose is the cheapest way for a screen to be wrong.
          </p>
          <p>
            PoseBusters checks each pose against a fixed battery of such tests.
            It was run to depth <b>{plaus.depth}</b> rather than to the{' '}
            {plaus.keep} that are kept, so that a compound whose best pose
            fails has a lower pose to fall back to and the list can still be
            filled from compounds that were examined.
          </p>
          <table style={{ marginBottom: 10 }}>
            <thead>
              <tr>
                <th>Check</th><th className="num">Poses rejected</th>
                <th>What it catches</th>
              </tr>
            </thead>
            <tbody>
              {Object.entries(plaus.rejectionsByCheck)
                .sort((a, b) => b[1] - a[1])
                .map(([k, v]) => (
                  <tr key={k}>
                    <td className="mono" style={{ fontSize: 12 }}>{k}</td>
                    <td className="num">{v}</td>
                    <td className="muted" style={{ fontSize: 12 }}>{({
                      'non-aromatic_ring_non-flatness': 'a saturated ring returned flat, or an aromatic one buckled',
                      internal_steric_clash: 'two atoms of the ligand closer than their radii allow',
                      minimum_distance_to_protein: 'ligand and protein atoms interpenetrating',
                      volume_overlap_with_protein: 'the ligand occupying space the protein already fills',
                      internal_energy: 'a strained conformer, measured against the free ligand',
                    })[k] || ''}</td>
                  </tr>
                ))}
            </tbody>
          </table>
          <p className="muted" style={{ fontSize: 12 }}>
            {plaus.posesChecked.toLocaleString()} poses checked at{' '}
            {plaus.secondsPerPose}&thinsp;s each. Counts are poses, not
            compounds, and one pose can fail several checks.
          </p>

          <Verdict label="What the plausibility filter changed" figures={[
            { n: `${plaus.survivors} / ${plaus.depth}`, k: 'compounds kept' },
            { n: String(plaus.removed), k: 'removed outright' },
            { n: String(plaus.lostBestPose), k: 'fell back to a lower pose' },
            { n: '0', k: 'changes to the top 100' },
          ]}>
            <p>
              <b>It is very nearly a no-op here, and that is the result.</b>{' '}
              {plaus.survivors} of {plaus.depth} compounds keep at least one
              valid pose, and the only one removed outright is{' '}
              {plaus.removedCompounds?.[0]
                && <b>{plaus.removedCompounds[0].name.toLowerCase()}</b>}
              {plaus.removedCompounds?.[0] && (
                <> (rank {plaus.removedCompounds[0].rank}, all{' '}
                {plaus.removedCompounds[0].poses} of its poses failed, on{' '}
                {plaus.removedCompounds[0].why.length} different checks).</>
              )}
            </p>
            <p>
              The filter earns its place anyway, for two reasons. It was fixed
              and run <i>before</i> the shortlist was defined, so the shortlist
              cannot be accused afterwards of resting on geometry nobody
              checked. And {plaus.lostBestPose} compounds did lose their
              top-ranked pose and now carry a lower one, so their scores on
              this page are not the scores the raw ranking gave them.
            </p>
          </Verdict>

          <Verdict kind="limit" label="What it does not test">
            <p>
              PoseBusters was run in its <span className="mono">dock</span>{' '}
              configuration, which has <b>no RMSD check</b>, because there is
              no reference pose for a compound that has never been
              co-crystallised with this enzyme. So these tests ask whether a
              pose is <i>possible</i>, never whether it is <i>right</i>. A
              chemically immaculate pose in entirely the wrong place passes
              every one of them, which is why the site rule below is a separate
              filter and not a refinement of this one.
            </p>
            <p>
              Bond orders on charged heterocycles (such as tetrazolate anions)
              are preserved from the prepared library templates prior to
              PoseBusters evaluation, and the conformer internal-energy ratio
              is evaluated only for molecules with at least one rotatable bond.
            </p>
          </Verdict>
        </>
      )}

      {sectionTab === 'shortlist' && sites && (
        <>
          <h2>5 &middot; Is it in the pocket we committed to?</h2>
          <p>
            Stage 01 established that no search box can both hold a drug-sized
            molecule and exclude residue 132, the residue the mutation changes.
            The consequence was accepted there and written down before anything
            was docked: <b>residue 132 is kept out of the ranking by a rule on
            the pose, not by the geometry of the box</b>. This is that rule,
            applied for the first time.
          </p>
          <p>
            A pose is <b>allosteric</b> if it contacts Arg119 of one chain, or
            both Trp124 and Trp267 of one chain, within 4.5&nbsp;&Aring;. It is{' '}
            <b>catalytic</b> if it contacts residue 132 of either chain. A pose
            that is both is <b>flagged</b>, and the rule from stage 01 says
            flagged poses are never silently assigned to either class.
          </p>
          <p className="muted" style={{ fontSize: 12 }}>
            This is the third and fourth bar of the funnel at the top of the
            page: {sites.checked} compounds in, {sites.qualifyBy.of}{' '}
            allosteric ({sites.counts.flagged} of them flagged for also
            reaching residue 132), {sites.pool} of those clearing the contact
            floor.
          </p>
          <table style={{ marginBottom: 10 }}>
            <thead>
              <tr>
                <th>Drug</th><th>Site</th><th className="num">Contacts</th>
                <th>Anchor residues</th><th>Outcome</th>
              </tr>
            </thead>
            <tbody>
              {Object.entries(sites.controls).map(([name, c]) => (
                <tr key={name}>
                  <td style={{ fontWeight: 600,
                    color: c.role === 'positive' ? KNOWN : NEG }}>{name}</td>
                  <td>{c.site === 'flagged'
                    ? <span className="tag warn">flagged</span>
                    : <span className="muted" style={{ fontSize: 12 }}>{c.site}</span>}</td>
                  <td className="num">{c.contacts}</td>
                  <td className="mono" style={{ fontSize: 11 }}>
                    {c.anchors.map((a, i) => (
                      <span key={a} style={{
                        color: a.endsWith('132') ? NEG : undefined,
                        fontWeight: a.endsWith('132') ? 700 : 400,
                      }}>{i ? ' ' : ''}{a}</span>
                    ))}
                  </td>
                  <td style={{ fontSize: 12 }}>
                    {c.inShortlist
                      ? <span style={{ color: KNOWN }}>in the shortlist</span>
                      : <span style={{ color: NEG }}>below the top 100</span>}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>

          <Verdict label="What the rule cost, in known inhibitors" figures={[
            { n: String(Object.values(sites.controls).filter((c) => c.site === 'flagged').length),
              k: 'approved inhibitor flagged' },
            { n: '0', k: 'lost to the contact floor' },
            { n: `${sites.removedByFloor}`, k: 'compounds held back by the floor' },
            { n: `${sites.qualifyBy.tryptophansOnly} / ${sites.qualifyBy.of}`,
              k: 'qualify on the tryptophan pair alone' },
          ]}>
            <p>
              The rule <b>flags</b> one approved inhibitor (ivosidenib, at
              shortlist rank #{siteRankOf('IVOSIDENIB')}) because its{' '}
              <i>docked</i> pose reaches residue 132 of chain B, whereas its
              crystal pose does not. That docked pose is stage 03&rsquo;s
              single redocking failure (4.15&nbsp;&Aring;). Following the stage
              01 rule, flagged poses are kept in the ranking carrying their
              flag rather than silently assigned or discarded.
            </p>
            <p>
              The contact floor of {sites.floor} residues cost <b>nothing</b>{' '}
              in controls, the weakest of the four being enasidenib at{' '}
              {sites.controls?.ENASIDENIB?.contacts ?? 16} contacting residues,
              and removed {sites.removedByFloor} compounds that satisfied the
              site rule on minimal contact (such as volatile anaesthetics and
              simple solvents). The floor is anchored to the contact count of
              the weakest compound known to bind this pocket, measured on this
              pocket.
            </p>
          </Verdict>

          <Verdict kind="limit" label="The rule is more permissive than it sounds">
            <p>
              Only <b>{sites.qualifyBy.arg119} of {sites.qualifyBy.of}</b>{' '}
              survivors reach Arg119, the pocket&rsquo;s one charged residue and
              the anchor used by olutasidenib and compound A.{' '}
              <b>{sites.qualifyBy.tryptophansOnly}</b> qualify on the
              Trp124/Trp267 pair alone, because those two side chains approach
              within <b>5.37&nbsp;&Aring;</b> of each other so a small molecule
              sitting between them contacts both. The tryptophan alternative
              cannot be dropped because ivosidenib depends on it (reaching
              neither chain&rsquo;s Arg119 at 7.78 and 8.80&nbsp;&Aring;). The{' '}
              {sites.floor}-residue contact floor exists to close that gap
              without imposing a size filter.
            </p>
          </Verdict>

          {sites.flagDepth && sites.depositedDepth?.length > 0 && (
            <Verdict kind="limit" label="How substantial is each flag?" figures={[
              { n: '0', k: 'atoms at residue 132, in all five crystal ligands' },
              { n: String(sites.flagDepth.atomsNear132Median),
                k: 'median atoms at residue 132, flagged poses' },
              { n: `${sites.flagDepth.flaggedBySingleAtom} / ${sites.flagDepth.n}`,
                k: 'flagged by a single atom' },
              { n: `${(100 * sites.flagDepth.ligandShareNear132Median).toFixed(0)}% vs ${(100 * sites.flagDepth.ligandShareNearAnchorsMedian).toFixed(0)}%`,
                k: 'of the ligand at 132, against the anchors' },
            ]}>
              <p>
                The rule is a yes/no on one cutoff, so it is worth asking how
                far past it these poses are. <b>All five deposited ligands
                have zero atoms within 4.5&nbsp;&Aring; of residue 132</b>,
                at {Math.min(...sites.depositedDepth.map((d) => d.minDist132)).toFixed(2)} to{' '}
                {Math.max(...sites.depositedDepth.map((d) => d.minDist132)).toFixed(2)}&nbsp;&Aring;.
                The flagged poses put a median of{' '}
                {sites.flagDepth.atomsNear132Median} atoms inside it, closest
                approach median {sites.flagDepth.minDist132Median.toFixed(2)}&nbsp;&Aring;,
                nearest {sites.flagDepth.minDist132Nearest.toFixed(2)}&nbsp;&Aring;.
              </p>
              <p>
                So two things are true at once. These are <b>allosteric poses,
                not catalytic ones</b>: a median of{' '}
                {(100 * sites.flagDepth.ligandShareNearAnchorsMedian).toFixed(0)}%
                of each ligand lies against the anchors and only{' '}
                {(100 * sites.flagDepth.ligandShareNear132Median).toFixed(0)}%
                against residue 132. But <b>the crystal ligands do not reach
                at all</b>, so reaching is a real departure from the only
                binding mode there is evidence for.
              </p>
              <p>
                <b>And the rule cannot be sharpened.</b> It discriminates on
                1.29&nbsp;&Aring; of margin, while redocking error in stage 03
                ran 0.23, 0.29, 0.67, 1.05 and <b>4.15&nbsp;&Aring;</b> over
                the five references. Ivosidenib is the proof: its crystal pose
                is 6.09&nbsp;&Aring; from residue 132 with no contact, its
                docked pose 3.47&nbsp;&Aring; with three atoms, and that
                docked pose is the 4.15&nbsp;&Aring; failure. A pose error of
                the size this method actually makes is enough to manufacture
                the contact. These numbers are therefore{' '}
                <b>reported and not thresholded</b>: any cut-off chosen now
                would be chosen after seeing them.
              </p>
            </Verdict>
          )}

          <h2>6 &middot; The outcome: the top {sites.rows.length}</h2>
          <p>
            One list, drawn from the {sites.checked} compounds whose best pose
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
            {list === 'top' && `Ranked by CNNscore among compounds that are physically valid, allosteric, and make at least ${sites.floor} residue contacts. ${sites.flaggedInTop} of them also reach residue 132 and are marked FLAGGED in place; the other ${sites.flaggedTotal - sites.flaggedInTop} flagged compounds rank below the cut.`}
            {list === 'thin' && `Passed the site rule on fewer than ${sites.floor} residue contacts. Held back, listed in full, not deleted.`}
          </p>
          <PoseTable rows={shown} limit={listLimit}
            showRank={list === 'top'} showDepth />
          {shown.length > listLimit && (
            <button className="tab" style={{ marginTop: 10 }}
              onClick={() => setListLimit((n) => n + 100)}>show more</button>
          )}

          {proto && (
            <>
              <h3>Protonation sensitivity</h3>
              <p>
                Every compound was docked across all protonation states
                enumerated by Dimorphite-DL at pH 7.1 &plusmn; 0.5 and ranked on
                its best state. To measure how much the ranking depends on
                minority ionisation states, the screen was re-ranked restricting
                each substance strictly to its single predominant reference
                charge at pH 7.1.
              </p>
              <Verdict label="How much protonation enumeration moves the list" figures={[
                { n: proto.spearman >= 0 ? `+${proto.spearman.toFixed(3)}` : proto.spearman.toFixed(3),
                  k: `Spearman across ${proto.substances.toLocaleString()} substances` },
                { n: `${proto.topOverlap} / ${proto.keep}`,
                  k: 'raw top-100 overlap' },
                ...(proto.shortlist ? [{
                  n: `${proto.shortlist.inBoth} / ${proto.shortlist.liveSize}`,
                  k: 'post-filter shortlist overlap',
                }] : []),
              ]}>
                <p>
                  Restricting to predominant charge states alone preserves the
                  broad library order (Spearman{' '}
                  {proto.spearman >= 0 ? '+' : ''}{proto.spearman.toFixed(3)})
                  {proto.shortlist && (
                    <> and retains <b>{proto.shortlist.inBoth} of{' '}
                    {proto.shortlist.liveSize}</b> shortlisted compounds after
                    the plausibility, site and contact filters</>
                  )}. The remaining movement measures how much the screen
                  relies on minority ionisation states enabled by the broad
                  pK<sub>a</sub> window.
                </p>
              </Verdict>
            </>
          )}

          <h2>7 &middot; Does an independent method agree?</h2>
          <p>
            Everything above is one method: gnina&rsquo;s CNN, scoring poses
            docked into deposited structures. <b>Boltz-2</b> asks the same
            question a different way, predicting the whole complex from
            sequence and SMILES rather than placing a ligand in a crystal
            structure, so it has no access to our boxes, our receptors or our
            pose search. It was run unsteered on purpose: no pocket
            constraint and no template, so the pose is its own answer and can
            be compared rather than held in place by construction.
          </p>
          {!boltz && (
            <p className="muted">
              Not yet run. <code>config/boltz2.yaml</code> holds the costing.
            </p>
          )}
          {boltz && (
            <>
              <p className="hits">
                {boltz.run.processed} of {boltz.run.submitted} compounds
                co-folded on {boltz.run.hardware}, {boltz.run.hours} h, about
                ${boltz.run.costUsd}. Peak{' '}
                {boltz.run.peakGpuMib?.toLocaleString()} MiB.
                One compound lost before the GPU: {boltz.run.lost}.
              </p>

              <h3>Its own controls come out at both ends of its own list</h3>
              <table style={{ marginBottom: 10 }}>
                <thead>
                  <tr>
                    <th>Compound</th>
                    <th className="num">Boltz rank</th>
                    <th className="num">Our rank</th>
                    <th className="num">p(binder)</th>
                    <th className="num" style={{ textTransform: 'none' }}>
                      log<sub>10</sub> IC<sub>50</sub> &micro;M</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {boltz.controls.map((c) => (
                    <tr key={c.compound}>
                      <td style={{ color: c.approvedIdh1 ? KNOWN : NEG,
                        fontWeight: 600 }}>{c.compound}</td>
                      <td className="num" style={{ fontWeight: 700 }}>
                        {c.boltzRank}</td>
                      <td className="num">{c.dockRank}</td>
                      <td className="num">{c.pBinder?.toFixed(3)}</td>
                      <td className="num">{c.predValue?.toFixed(3)}</td>
                      <td className="muted" style={{ fontSize: 12 }}>
                        {c.approvedIdh1
                          ? 'approved, names R132C'
                          : 'IDH2-selective, our near-negative'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <Verdict kind="limit" label="Why this is reported and never ranked on"
                figures={[
                  { n: boltz.controls[0]?.compound, k: 'its rank 1' },
                  { n: boltz.controls[boltz.controls.length - 1]?.compound,
                    k: `its rank ${boltz.poseRule.total}` },
                ]}>
                <p>
                  Three of these four are <b>approved inhibitors of this exact
                  mutant</b>, and they span rank 1 to rank{' '}
                  {boltz.poseRule.total}, the widest spread the list allows. A
                  score whose own positive controls land at both ends of its
                  own ranking cannot order this library. Enasidenib sitting
                  low is <i>not</i> evidence of discrimination once ivosidenib
                  sits lower.
                </p>
              </Verdict>

              <h3>Most of its complexes are not physically valid</h3>
              <p>
                The same PoseBusters configuration step 4 used, so the two
                columns are comparable. This matters more here than it does
                for docking: docking moved a conformer that was already valid,
                whereas Boltz-2 generates every ligand coordinate itself.
              </p>
              <div style={{ display: 'flex', gap: 8, flexWrap: 'wrap', marginBottom: 10 }}>
                <span className="tag" style={{ borderColor: KNOWN, color: KNOWN, fontWeight: 600 }}>
                  {boltz.posebusters.pass} pass
                </span>
                <span className="tag warn">{boltz.posebusters.fail} fail</span>
                <span className="tag">{boltz.posebusters.notAssessed} not assessed</span>
              </div>
              <table style={{ marginBottom: 10 }}>
                <thead>
                  <tr>
                    <th>Failed check</th><th className="num">n</th>
                    <th>What it is a check on</th>
                  </tr>
                </thead>
                <tbody>
                  {boltz.posebusters.checks.map((c) => (
                    <tr key={c.check}>
                      <td className="mono" style={{ fontSize: 12 }}>{c.check}</td>
                      <td className="num" style={{ fontWeight: 700 }}>{c.n}</td>
                      <td className="muted" style={{ fontSize: 12,
                        color: c.scope === 'ligand' ? undefined : NEG }}>
                        {c.scope === 'ligand'
                          ? 'the ligand on its own'
                          : 'the pose against its own receptor'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <Verdict label="What the failures are, and are not">
                <p>
                  Only <b>{boltz.posebusters.onLigandAlone}</b> of the
                  failures are checks on the ligand by itself: bond lengths,
                  bond angles, ring flatness, internal energy. The other{' '}
                  <b>{boltz.posebusters.onComplex}</b> are the pose against
                  its own protein, mostly a steric clash, measured down to
                  2.10 &Aring; heavy-atom contacts against Gln277 and Ser280,
                  the cross-subunit residues. <b>Boltz-2&rsquo;s ligand
                  chemistry is sound here and its packing is not.</b> And
                  because the receptor is predicted too, such a clash may be
                  the protein&rsquo;s geometry rather than the
                  ligand&rsquo;s, which is not true of docking into a crystal
                  structure.
                </p>
              </Verdict>

              <h3>Where it puts the ligand, against where we did</h3>
              <p>
                The <i>same</i> stage 01 site rule, applied through the same
                module, so the two tracks are judged by one piece of code
                rather than by two that agree today.
              </p>
              <table style={{ marginBottom: 10 }}>
                <thead>
                  <tr>
                    <th>Our verdict</th><th>Boltz verdict</th>
                    <th className="num">Compounds</th>
                  </tr>
                </thead>
                <tbody>
                  {boltz.poseRule.cross.map((c) => (
                    <tr key={`${c.docking}-${c.boltz}`}>
                      <td>{c.docking}</td>
                      <td style={{ fontWeight: c.docking === c.boltz ? 700 : 400 }}>
                        {c.boltz}</td>
                      <td className="num" style={{ fontWeight: 700 }}>{c.n}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <p className="hits">
                Identical verdict on {boltz.poseRule.identical} of{' '}
                {boltz.poseRule.total}. The affinity orders are independent
                too: Spearman{' '}
                {boltz.agreement?.spearman >= 0 ? '+' : ''}
                {boltz.agreement?.spearman} at p = {boltz.agreement?.pValue},
                n = {boltz.agreement?.n}, which is not significant.
              </p>

              <h3>
                And it does not settle the flagged compounds, which is what it
                was for
              </h3>
              <table style={{ marginBottom: 10 }}>
                <thead>
                  <tr>
                    <th>Compound</th><th>Boltz verdict</th><th>PoseBusters</th>
                    <th className="num">Atoms near 132, Boltz</th>
                    <th className="num">ours</th>
                  </tr>
                </thead>
                <tbody>
                  {boltz.gapG9.rows.map((r) => (
                    <tr key={r.compound}>
                      <td>{r.compound}</td>
                      <td style={{ fontWeight: r.boltz === 'catalytic' ? 700 : 400,
                        color: r.boltz === 'catalytic' ? NEG : undefined }}>
                        {r.boltz}</td>
                      <td style={{ color: r.posebusters === 'pass' ? undefined : NEG,
                        fontWeight: r.posebusters === 'pass' ? 700 : 400 }}>
                        {r.posebusters}</td>
                      <td className="num">{r.near132Boltz}</td>
                      <td className="num">{r.near132Dock}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <Verdict kind="limit" label="Gap G9 stays open"
                figures={[
                  { n: boltz.gapG9.notPassingPosebusters, k: `of ${boltz.gapG9.flagged} fail PoseBusters` },
                  { n: boltz.gapG9.boltzVerdicts.catalytic ?? 0,
                    k: 'reach 132 on both methods' },
                ]}>
                <p>
                  This run was commissioned largely to arbitrate the flagged
                  compounds. Read at face value it clears{' '}
                  {boltz.gapG9.flagged - (boltz.gapG9.boltzVerdicts.catalytic ?? 0)}{' '}
                  of {boltz.gapG9.flagged} of them. That reading is not
                  available: <b>{boltz.gapG9.notPassingPosebusters} of the{' '}
                  {boltz.gapG9.flagged} predictions fail PoseBusters</b>, the
                  two methods agree at chance level, and the arbitrator puts
                  an approved inhibitor of this mutant last of{' '}
                  {boltz.poseRule.total}. The gap therefore changes from
                  &ldquo;no independent method has been tried&rdquo; to
                  &ldquo;the independent method available was tried and is not
                  fit to arbitrate on this target&rdquo;, which is a result
                  rather than an omission.
                </p>
              </Verdict>

              <h3>What the run does support</h3>
              <p className="hits">
                Top 20 on both methods <i>and</i> passing PoseBusters:{' '}
                <b>{boltz.agreement?.concordantAndValid?.join(', ')}</b>.
                One of those is a positive control and the rest are all
                imidazole antifungals, so this is one chemotype plus a
                control, not {boltz.agreement?.concordantAndValid?.length}{' '}
                independent hits. Nothing here changes the top 100 or its
                order.
              </p>
            </>
          )}

          <h2>8 &middot; What the result rests on</h2>
          <p>
            Each shortlisted compound takes its score from whichever of the
            three structures scored it best. This is how that choice fell out,
            and it is the one number on this page that is reported without an
            answer.
          </p>
          <table style={{ marginBottom: 10 }}>
            <thead>
              <tr>
                <th>Structure</th><th>Variant</th>
                <th className="num">Shortlist entries</th><th>Note</th>
              </tr>
            </thead>
            <tbody>
              {STRUCTURES.map((s) => {
                const key = s.key.split('_')[0]
                const n = byEntry.find(([e]) => e === key)?.[1] ?? 0
                return (
                  <tr key={s.key}>
                    <td className="mono">{key.toUpperCase()}</td>
                    <td style={{ color: s.variant === 'R132C' ? KNOWN : undefined,
                      fontWeight: s.variant === 'R132C' ? 600 : 400 }}>{s.variant}</td>
                    <td className="num" style={{
                      fontWeight: 700,
                      color: n > 50 ? NEG : undefined,
                    }}>{n}</td>
                    <td className="muted" style={{ fontSize: 12 }}>{s.note}</td>
                  </tr>
                )
              })}
            </tbody>
          </table>

          <h3>Why the imbalance cannot be fixed</h3>
          <p>
            The obvious repair is to add more R132C structures. There are none
            to add. Every human IDH1 entry in the PDB was listed on
            27&nbsp;November&nbsp;2026 (UniProt O75874, 64 entries) and four
            carry R132C:
          </p>
          <table style={{ marginBottom: 10 }}>
            <thead>
              <tr>
                <th>Entry</th><th>Mutation</th><th className="num">Resolution</th>
                <th>Ligand</th><th>Usable here</th>
              </tr>
            </thead>
            <tbody>
              {[
                ['6IO0', 'R132C', '2.20', 'compound A', true,
                 'the only R132C entry without the resistance substitution'],
                ['7PJM', 'R132C, S280F', '2.10', 'none', false,
                 'ivosidenib-resistant double mutant'],
                ['7PJN', 'R132C, S280F', '2.45', 'DS-1001', false,
                 'ivosidenib-resistant double mutant'],
                ['8BAY', 'R132C, S280F', '2.35', '3-butyl-2-OG', false,
                 'ivosidenib-resistant double mutant'],
              ].map(([id, mut, res, lig, ok, why]) => (
                <tr key={id}>
                  <td className="mono">{id}</td>
                  <td style={{ color: ok ? undefined : NEG }}>{mut}</td>
                  <td className="num">{res} &Aring;</td>
                  <td className="muted" style={{ fontSize: 12 }}>{lig}</td>
                  <td style={{ fontSize: 12 }}>
                    {ok ? <span className="tag">yes</span>
                      : <span className="tag warn">no</span>}
                    <span className="muted"> {why}</span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="muted" style={{ fontSize: 12, marginBottom: 14 }}>
            S280F is the substitution that confers ivosidenib resistance, so
            those three are a resistant pocket and the wrong receptor for this
            question. Nothing has been deposited since the stage 01 survey.
            <b> 6IO0 is not merely the only R132C structure in this set, it is
            the only usable one in the world</b>, so{' '}
            {byEntry.find(([e]) => e === '6io0')?.[1] ?? 0} of {sites.rows.length} is a
            hard structural limit rather than a selection artefact.
          </p>

          <h3>And why no clean positive control is possible</h3>
          <p>
            Checked on the same date. Every approved mutant-IDH1 inhibitor has
            a deposited IDH1 complex:
          </p>
          <table style={{ marginBottom: 10 }}>
            <thead>
              <tr>
                <th>Drug</th><th>Ligand</th><th>IDH1 structures</th>
                <th>In our receptor set</th><th>Role it can play</th>
              </tr>
            </thead>
            <tbody>
              {[
                ['OLUTASIDENIB', 'PWV', '6U4J', true,
                 'recall: docked into its own co-crystal'],
                ['IVOSIDENIB', 'IV3', '8T7O', true,
                 'recall: docked into its own co-crystal'],
                ['VORASIDENIB', '9UO', '6ADG (3.00 A), 6VEI (2.10 A)', false,
                 'PREDICTION here, because 6VEI is deliberately withheld'],
                ['ENASIDENIB', '\u2014', 'none (5I96 is IDH2)', false,
                 'the only IDH1-active compound with no IDH1 structure'],
              ].map(([drug, lig, st, inset, role]) => (
                <tr key={drug}>
                  <td style={{ fontWeight: 600,
                    color: drug === 'ENASIDENIB' ? NEG : KNOWN }}>{drug}</td>
                  <td className="mono">{lig}</td>
                  <td className="mono" style={{ fontSize: 11.5 }}>{st}</td>
                  <td>{inset ? <span className="tag">yes</span>
                    : <span className="muted" style={{ fontSize: 12 }}>no</span>}</td>
                  <td className="muted" style={{ fontSize: 12 }}>{role}</td>
                </tr>
              ))}
            </tbody>
          </table>

          <Verdict kind="limit" label="The two things this result rests on" figures={[
            { n: `${byEntry.find(([e]) => e === '8t7o')?.[1] ?? 0} / ${sites.rows.length}`,
              k: 'from 8T7O, an R132H structure' },
            { n: `${byEntry.find(([e]) => e === '6io0')?.[1] ?? 0} / ${sites.rows.length}`,
              k: 'from 6IO0, the only usable R132C entry that exists' },
            { n: '1', k: 'positive control that is a prediction, not recall' },
          ]}>
            <p>
              The shortlist is overwhelmingly a product of <b>8T7O</b>, which
              carries <b>R132H and not the R132C this work targets</b>. 8T7O
              also has the largest search region of the three at
              21.3&nbsp;&Aring;, and stage 05 measured Vina&rsquo;s size
              dependence as strongest there. So the biggest box in a
              proxy-variant structure is supplying most of the list, and
              &ldquo;best of three structures&rdquo; has quietly become
              &ldquo;whichever box was roomiest&rdquo;.
            </p>
            <p>
              Chapter 2 justifies R132H as a proxy on Deng&rsquo;s published
              argument that the interface pocket is separated from the
              substituted residue, so this is not a fault in the structure
              selection. It is a fault in <i>pooling</i>: the per-structure
              ranking is reported for every compound for this reason, and the
              decision about which structure leads is still unmade.
            </p>
            <p>
              <b>And the control set cannot be strengthened.</b> All three
              approved inhibitors are crystallised in this pocket, released
              between 2018 and 2020, so for any method trained on the PDB
              there is no positive control it has not already seen. This
              screen has one only because <span className="mono">6VEI</span>,
              a 2.10&nbsp;&Aring; vorasidenib complex as good as either
              receptor actually used, is <b>deliberately withheld</b>. That
              withholding is the entire validation available on this target:
              it is recorded in{' '}
              <span className="mono">config/receptors.yaml</span> as a
              hold-out, and adding 6VEI would gain a fourth structure and
              destroy the only control, which is a bad trade.
            </p>
            <p>
              The one compound no PDB-trained method can have memorised is{' '}
              <b>enasidenib</b>, whose sole deposited appearance is an IDH2
              structure. It binds mutant IDH1 only at 48 to 78&nbsp;&micro;M,
              so it tests a low bar, ranking a weak binder above the bulk of
              the library and below the potent ones. It is a low bar that
              cannot be cleared by recall, which is more than can be said for
              the other three.
            </p>
          </Verdict>
        </>
      )}

      {sectionTab === 'overview' && (
      <StepConclusion
        headline={sites
          ? `${data.count.toLocaleString()} substances narrow under the enrichment-validated consensus score (CNNscore + CNN_VS) to a top ${sites.rows.length} that are physically valid, allosteric and in real contact with the pocket, all three IDH1 inhibitors inside it; ${sites.flaggedInTop} of those 100 also reach residue 132 and are flagged rather than clean, and ${byEntry.find(([e]) => e === '8t7o')?.[1] ?? 0} of the 100 come from an R132H proxy structure.`
          : `On the pooled list the approved IDH1 inhibitors rank ${
            [ctl.OLUTASIDENIB, ctl.IVOSIDENIB, ctl.VORASIDENIB]
              .filter(Boolean).map((c) => c.rank).join(', ')
          } of ${data.count.toLocaleString()}, ordered by the ChEMBL-validated consensus score (CNNscore + CNN_VS).`}
        figures={sites ? [
          { n: data.count.toLocaleString(), k: 'substances ranked' },
          { n: String(sites.rows.length), k: 'shortlisted' },
          { n: `${sites.flaggedInTop} of ${sites.rows.length}`, k: 'flagged, and kept' },
          { n: `#${siteRankOf('OLUTASIDENIB')}`, k: 'olutasidenib' },
          { n: `#${siteRankOf('VORASIDENIB')}`, k: 'vorasidenib, the clean control' },
        ] : [
          { n: data.count.toLocaleString(), k: 'substances ranked' },
          { n: `#${ctl.OLUTASIDENIB?.rank ?? '—'}`, k: 'olutasidenib' },
          { n: `#${ctl.IVOSIDENIB?.rank ?? '—'}`, k: 'ivosidenib' },
          { n: `#${ctl.VORASIDENIB?.rank ?? '—'}`, k: 'vorasidenib, the clean control' },
          { n: `#${ctl.ENASIDENIB?.rank ?? '—'}`, k: 'enasidenib, the weak control' },
        ]}
        next={{ step: '06', slug: 'safety', title: 'Child safety', ready: ready?.has('safety') }}
        onOpen={onOpen}
      >
        <p>
          Two post-docking filters narrow the raw ranking to a defensible
          shortlist: PoseBusters plausibility (removing physically impossible
          geometries) and the stage 01 site rule with its {sites?.floor ?? 12}-contact
          floor (flagging {sites?.counts?.flagged ?? '—'} poses that reach
          residue 132 and removing non-specific small molecules pulled up by
          CNNscore&rsquo;s small-molecule bias). The pooled shortlist remains
          heavily weighted toward 8T7O, an R132H structure with the largest
          search box, so per-structure scores are carried on every row.
        </p>
        <p>
          <b>How the ranking score was chosen, and what remains open.</b> The
          primary score (<code>consensus_cs_cv</code>, a 50/50 percentile-rank
          consensus of <code>CNNscore</code> and <code>CNN_VS</code>) was
          selected on an independent ChEMBL R132C benchmark of 50 diverse
          actives against 75 experimentally measured mutant-IDH1 inactives and
          496 property-matched library decoys (BEDROC20 = 0.520, EF1% = 10.92×
          to 12.42×, AUC = 0.773), removing the earlier circularity of choosing
          the score on the three approved controls. Unsteered Boltz-2 failed to
          order the controls, and seed-variance testing confirms that the top{' '}
          {sites?.rows?.length ?? 100} should be treated as a candidate pool
          rather than a strict rank order; the full top{' '}
          {sites?.rows?.length ?? 100} passes into step 06 to be characterised
          on paediatric safety independently of binding rank.
        </p>
      </StepConclusion>
      )}
    </>
  )
}
