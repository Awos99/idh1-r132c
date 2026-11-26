import { useEffect, useMemo, useState } from 'react'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'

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
    <svg width={width} height={height} role="img"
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

export default function ScreeningStage({ stage, onOpen, ready, facts }) {
  const [data, setData] = useState(null)
  const [bias, setBias] = useState(null)
  const [q, setQ] = useState('')
  const [sort, setSort] = useState('rank')
  const [limit, setLimit] = useState(100)
  const [onlyKnown, setOnlyKnown] = useState(false)

  useEffect(() => {
    fetch('/data/screen/ranking.json').then((r) => (r.ok ? r.json() : null))
      .then(setData).catch(() => setData(null))
    fetch('/data/screen/size_bias.json').then((r) => (r.ok ? r.json() : null))
      .then(setBias).catch(() => setBias(null))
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
  const positives = Object.entries(ctl).filter(([, c]) => c.role === 'positive')
  const independent = positives.filter(([, c]) => !c.recall)

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle}</p>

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

      <Band hint="the measurement, then what it bounds">Analysis</Band>

      <h2>Where the drugs we already know land</h2>
      <p>
        The library contains all four approved mutant-IDH1 inhibitors. They are
        the only compounds here known to bind this enzyme, so they are the
        screen's own positive controls, and they are the first thing to look
        at: a ranking that cannot find them is not a ranking to trust on
        anything else.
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
        better. Enasidenib is IDH2-selective, so it is a near-negative:
        a method that ranks it above the IDH1 drugs is discriminating badly.
      </p>

      <Verdict label="What the controls say" figures={[
        ...positives.slice(0, 2).map(([n, c]) => ({
          n: `#${c.rank}`, k: n.toLowerCase(),
        })),
        { n: `#${ctl.ENASIDENIB?.rank ?? '—'}`, k: 'enasidenib (IDH2 only)' },
      ]}>
        <p>
          Olutasidenib and ivosidenib come out {positives.slice(0, 2)
            .map(([, c]) => `${c.rank}`).join(' and ')} of{' '}
          {data.count.toLocaleString()}, and the IDH2-selective near-negative
          is well below both. On the pooled list the method puts the right
          compounds at the top.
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

      <h2>The ranking</h2>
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
                  {neg && <span className="tag warn" style={{ marginLeft: 6 }}>IDH2 only</span>}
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
              usable either: it ranks the IDH2-selective near-negative above
              all three IDH1 drugs.
            </p>
            <p>
              That leaves CNNscore and CNN_VS, and the choice between them was
              not obvious. <span className="mono">CNN_VS</span> is the more
              size-neutral of the two. <span className="mono">CNNscore</span>{' '}
              is the better discriminator, which is the property a screen
              actually needs, so it orders the list and CNN_VS is reported
              beside it as the size-balanced cross-check.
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
              <b>CNNscore is biased towards small compounds</b>, rho &minus;0.35
              to &minus;0.54, which is the one measure CNN_VS wins. It shows in
              the list: chloroform, four heavy atoms, and dimercaprol, six, sit
              in the top fifteen. Neither can make the contacts the site rule
              asks for, so the pose filter is expected to remove them, and
              until that step runs the list carries them.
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

      <StepConclusion
        headline={`On the pooled list the three approved IDH1 inhibitors rank ${
          [ctl.OLUTASIDENIB, ctl.IVOSIDENIB, ctl.VORASIDENIB]
            .filter(Boolean).map((c) => c.rank).join(', ')
        } of ${data.count.toLocaleString()} and the IDH2-selective near-negative is ${
          ctl.ENASIDENIB?.rank ?? '—'}, but two of those three scores come from the drug's own co-crystal, so the list is not yet evidence that the method finds unknown binders.`}
        figures={[
          { n: data.count.toLocaleString(), k: 'substances ranked' },
          { n: `#${ctl.OLUTASIDENIB?.rank ?? '—'}`, k: 'olutasidenib' },
          { n: `#${ctl.IVOSIDENIB?.rank ?? '—'}`, k: 'ivosidenib' },
          { n: `#${ctl.VORASIDENIB?.rank ?? '—'}`, k: 'vorasidenib, the clean control' },
          { n: `#${ctl.ENASIDENIB?.rank ?? '—'}`, k: 'enasidenib, the near-negative' },
        ]}
        next={{ step: '06', slug: 'safety', title: 'Safety', ready: ready?.has('safety') }}
        onOpen={onOpen}
      >
        <p>
          Three things have to happen before this list becomes a shortlist, and
          each will be judged by what it changes here rather than by argument.
          A pose plausibility check, because a compound can be held high by a
          pose no chemistry allows. The site rule from step 01, because a pose
          that reaches residue 132 is sitting at the catalytic site and is not
          an allosteric hit. And a decision about which structure leads, because
          pooling three structures hides that the only R132C entry is the one
          where the approved drugs do worst.
        </p>
      </StepConclusion>
    </>
  )
}
