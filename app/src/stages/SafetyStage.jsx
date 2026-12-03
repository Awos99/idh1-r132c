import { useEffect, useMemo, useState } from 'react'
import Verdict from '../components/Verdict.jsx'
import { Band, Inputs, StepConclusion } from '../components/StepFrame.jsx'
import { SafetyPhase1 } from '../components/Phase1Panel.jsx'

/*
  Step 6: the paediatric safety axis. SO3.1, SO3.2 and SO3.3.

  Two sources, neither of which reaches all 100 compounds, reported side by
  side and never merged. The page follows the argument rather than the data
  model: what the label says, then what the registry documents, then the two
  crossed against each other, then every compound with the evidence behind
  its own two verdicts.

  THE PAGE STATES NO NUMBER IT DOES NOT READ. Everything numeric comes from
  `/data/safety/*.json`, written by `pipeline/05_safety/08_export_app.py`, or
  from `facts.json`. The age-12 line in the first panel is derived from the
  approved inhibitors' own labels in the data, not typed in, so if a new
  approval lowers it the figure moves by itself.
*/

const KNOWN = '#1F4E79'   // an approved mutant-IDH1 inhibitor, the comparator
const WARN = '#C62828'    // a positive statement against paediatric use
const GOOD = '#2A9D8F'    // establishes paediatric use

// Which regulatory positions amount to "something establishes use". Used only
// to colour and group; the ladder itself lives in config/safety.yaml and
// arrives in `orders.regulatory`.
const ESTABLISHING = new Set(['established', 'mixed_establishing'])

function fmt(v, d = 0) {
  return v == null ? '—' : Number(v).toLocaleString('en-GB',
    { minimumFractionDigits: d, maximumFractionDigits: d })
}

/**
 * Establishing age against the age at which lesions form.
 *
 * This is the one panel the thesis exists to produce, and it is the viewer's
 * version of chapter 2's Figure 2.8. Each bar runs from the youngest age its
 * label establishes use at to adulthood, so a bar reaching left of the
 * approved inhibitors' line is a compound with paediatric evidence where the
 * approved drugs have none.
 *
 * Drawn as inline SVG, like every other chart here: `pgfplots` is not
 * installed on this project's machine and the thesis figures are hand-drawn
 * for the same reason, so the viewer does not add a charting dependency for
 * one panel.
 *
 * The bar is NOT a claim of safety. It is a claim about what a regulator has
 * already reviewed, which is the only thing a label supports, and the caption
 * says so because the distinction is the whole point of the chapter.
 */
function AgeStrip({ rows, gate, width = 640 }) {
  if (!rows.length) return null
  const pad = { l: 186, r: 28, t: 26, b: 34 }
  const row = 18
  const height = pad.t + pad.b + rows.length * row
  const x1 = 18   // the ceiling of the axis: adulthood, in years
  const sx = (v) => pad.l + (Math.min(x1, v) / x1) * (width - pad.l - pad.r)
  const ticks = [0, 2, 4, 6, 8, 10, 12, 14, 16, 18]
  const anyCombo = rows.some((r) => r.ageFromCombination)
  return (
    <figure style={{ margin: '4px 0 0' }}>
      <svg viewBox={`0 0 ${width} ${height}`} width="100%" role="img"
        aria-label="establishing age per compound, against the approved inhibitors">
        {gate != null && (
          <>
            <rect x={sx(0)} y={pad.t - 6} width={sx(gate) - sx(0)}
              height={height - pad.t - pad.b + 12} fill={WARN} opacity="0.06" />
            <line x1={sx(gate)} x2={sx(gate)} y1={pad.t - 6}
              y2={height - pad.b + 6} stroke={WARN} strokeWidth="1"
              strokeDasharray="3 2" />
            <text x={sx(gate) - 4} y={pad.t - 12} fontSize="9.5" fill={WARN}
              textAnchor="end">
              no approved inhibitor authorised below {fmt(gate)}
            </text>
          </>
        )}
        {ticks.map((t) => (
          <g key={t}>
            <line x1={sx(t)} x2={sx(t)} y1={height - pad.b + 2}
              y2={height - pad.b + 5} stroke="#b9b6ad" />
            <text x={sx(t)} y={height - pad.b + 16} fontSize="9.5"
              fill="#8c897f" textAnchor="middle">{t}</text>
          </g>
        ))}
        <text x={(pad.l + width - pad.r) / 2} y={height - 3} fontSize="9.5"
          fill="#8c897f" textAnchor="middle">age, years</text>
        {rows.map((r, i) => {
          const y = pad.t + i * row + row / 2
          const colour = r.control ? KNOWN : GOOD
          const ageLabel = r.minAge === 0 ? 'birth' : fmt(r.minAge, r.minAge < 1 ? 2 : 0)
          return (
            <g key={r.name}>
              <text x={pad.l - 42} y={y + 3.5} fontSize="10" textAnchor="end"
                fill={r.control ? KNOWN : '#3c3a35'}
                fontWeight={r.control ? 600 : 400}>
                {r.name.toLowerCase()}{r.ageFromCombination ? ' *' : ''}
              </text>
              <text x={pad.l - 10} y={y + 3.5} fontSize="9"
                fill="#8c897f" textAnchor="end">{ageLabel}</text>
              <line x1={sx(r.minAge)} x2={sx(x1)} y1={y} y2={y}
                stroke={colour} strokeWidth="4" opacity={r.control ? 1 : 0.75}
                strokeLinecap="round" />
              <circle cx={sx(r.minAge)} cy={y} r="3.2" fill={colour} />
            </g>
          )
        })}
      </svg>
      <figcaption className="muted" style={{ fontSize: 12, marginTop: 6 }}>
        Each bar starts at the youngest age that compound&rsquo;s own FDA label
        establishes paediatric use from. Blue is an approved mutant-IDH1
        inhibitor. A bar is evidence that a regulator has already reviewed
        paediatric use for <em>some</em> indication, which is not evidence of
        safety in enchondromatosis and not a dose.
        {anyCombo && ' An asterisk (*) marks an age taken from a combination product label.'}
      </figcaption>
    </figure>
  )
}

/** The ladder, as counts, with each rung's meaning beside it. */
function Ladder({ order, meaning, counts, total, colour }) {
  const max = Math.max(...order.map((k) => counts[k] || 0), 1)
  return (
    <table>
      <thead>
        <tr>
          <th>Position</th><th>What it means</th>
          <th className="num">Compounds</th><th style={{ width: 120 }}></th>
        </tr>
      </thead>
      <tbody>
        {order.map((k) => (
          <tr key={k}>
            <td className="mono" style={{ color: colour(k) }}>{k}</td>
            <td className="muted" style={{ fontSize: 12.5 }}>{meaning[k]}</td>
            <td className="num">{counts[k] || 0}</td>
            <td>
              <div style={{
                height: 8, borderRadius: 4, background: colour(k),
                opacity: 0.75,
                width: `${((counts[k] || 0) / max) * 100}%`,
              }} />
            </td>
          </tr>
        ))}
        <tr>
          <td><b>total</b></td><td></td>
          <td className="num"><b>{total}</b></td><td></td>
        </tr>
      </tbody>
    </table>
  )
}

/**
 * The two axes crossed, which is the SO3.3 deliverable.
 *
 * Deliberately a table of counts and not a score. The project's objective
 * commits to keeping the axes "kept separate and reported separately rather
 * than merged into a single weighted score", so there is nothing here to sort
 * by: a reader picks a cell, and the cumulative walk underneath says how many
 * compounds they would have if they drew the line there.
 */
function CrossTab({ axis, onPick, picked }) {
  const { orders, crosstab } = axis
  const at = (r, e) => crosstab.find((c) => c.regulatory === r && c.exposure === e)?.n || 0
  const colTotal = (e) => orders.regulatory.reduce((s, r) => s + at(r, e), 0)
  const rowTotal = (r) => orders.exposure.reduce((s, e) => s + at(r, e), 0)
  const max = Math.max(...crosstab.map((c) => c.n), 1)
  return (
    <div style={{ overflowX: 'auto' }}>
      <table>
        <thead>
          <tr>
            <th>Label says \ registry documents</th>
            {orders.exposure.map((e) => (
              <th key={e} className="num" style={{ fontSize: 10.5 }}>
                {e.replace(/_/g, ' ')}
              </th>
            ))}
            <th className="num">all</th>
          </tr>
        </thead>
        <tbody>
          {orders.regulatory.filter((r) => rowTotal(r) > 0).map((r) => (
            <tr key={r}>
              <td className="mono" style={{ fontSize: 11.5 }}>{r}</td>
              {orders.exposure.map((e) => {
                const n = at(r, e)
                const on = picked && picked.r === r && picked.e === e
                return (
                  <td key={e} className="num" style={{ padding: 2 }}>
                    <button
                      onClick={() => onPick(n ? { r, e } : null)}
                      disabled={!n}
                      title={n ? `show the ${n} compound(s) in this cell` : 'empty'}
                      style={{
                        width: '100%', border: on ? `1px solid ${KNOWN}` : '1px solid transparent',
                        borderRadius: 4, padding: '5px 8px', cursor: n ? 'pointer' : 'default',
                        font: 'inherit', fontVariantNumeric: 'tabular-nums',
                        textAlign: 'right', color: n ? 'var(--ink)' : 'var(--ink-faint)',
                        background: n
                          ? `color-mix(in srgb, ${ESTABLISHING.has(r) ? GOOD : KNOWN} ${(n / max) * 26}%, transparent)`
                          : 'none',
                      }}>
                      {n || '·'}
                    </button>
                  </td>
                )
              })}
              <td className="num muted">{rowTotal(r)}</td>
            </tr>
          ))}
          <tr>
            <td><b>all</b></td>
            {orders.exposure.map((e) => (
              <td key={e} className="num"><b>{colTotal(e)}</b></td>
            ))}
            <td className="num"><b>{axis.summary.compounds}</b></td>
          </tr>
        </tbody>
      </table>
    </div>
  )
}

/** The verbatim sentence behind each of one compound's label verdicts. */
function LabelEvidence({ rows, colour }) {
  if (!rows?.length) {
    return <p className="muted" style={{ fontSize: 12.5 }}>
      No FDA label was retrieved for this molecule, so SO3.1 cannot reach it.
    </p>
  }
  return (
    <div className="list">
      {rows.map((r, i) => (
        <div key={`${r.labelId}-${i}`} className="row"
          style={{ display: 'block', padding: '8px 0' }}>
          <div style={{ display: 'flex', gap: 8, alignItems: 'baseline',
            flexWrap: 'wrap' }}>
            <span className="mono" style={{ color: colour(r.rung) }}>{r.rung}</span>
            <b style={{ fontSize: 12.5 }}>{r.brand || '(no brand name)'}</b>
            <span className="muted mono" style={{ fontSize: 11 }}>{r.labelId}</span>
            {r.age != null && (
              <span className="tag">from {fmt(r.age, r.age < 1 ? 1 : 0)} y</span>
            )}
            {r.substances > 1 && (
              <span className="tag warn">{r.substances} substances</span>
            )}
            {r.ambiguous && <span className="tag warn">read this one</span>}
          </div>
          <p className="muted" style={{ fontSize: 11.5, margin: '3px 0 0' }}>
            {r.section || 'no section'} · effective {r.effective || '—'}
            {r.route ? ` · ${r.route.toLowerCase()}` : ''}
          </p>
          {r.evidence ? (
            <p style={{ fontSize: 12.5, margin: '5px 0 0', paddingLeft: 10,
              borderLeft: '2px solid var(--rule-strong)', color: 'var(--ink-soft)' }}>
              {r.evidence}
            </p>
          ) : (
            <p className="muted" style={{ fontSize: 12, margin: '5px 0 0' }}>
              {r.why || 'no paediatric statement on this label'}
            </p>
          )}
        </div>
      ))}
    </div>
  )
}

/** One compound's paediatric studies, as the registry posted them. */
function StudyEvidence({ rows }) {
  if (!rows?.length) {
    return <p className="muted" style={{ fontSize: 12.5 }}>
      No confirmed study admitting children names this molecule in its own
      intervention list.
    </p>
  }
  const ordered = [...rows].sort((a, b) =>
    ((b.under18 || 0) > 0 ? 1 : 0) - ((a.under18 || 0) > 0 ? 1 : 0)
    || (b.hasResults ? 1 : 0) - (a.hasResults ? 1 : 0)
    || (b.under18 || 0) - (a.under18 || 0)
    || a.nct.localeCompare(b.nct))
  const shown = ordered.slice(0, 40)
  return (
    <>
      <table>
        <thead>
          <tr>
            <th>Study</th><th className="num">n</th><th>Ages admitted</th>
            <th className="num">&le;18</th><th className="num">F / M</th>
            <th className="num">interventions</th>
          </tr>
        </thead>
        <tbody>
          {shown.map((s) => (
            <tr key={s.nct}>
              <td>
                <a href={`https://clinicaltrials.gov/study/${s.nct}`}
                  target="_blank" rel="noreferrer" className="mono"
                  style={{ fontSize: 11.5 }}>{s.nct}</a>
                <div className="muted" style={{ fontSize: 11.5 }}>{s.title}</div>
              </td>
              <td className="num">{fmt(s.enrollment)}</td>
              <td className="muted" style={{ fontSize: 11.5 }}>
                {s.minAge || '—'}{s.maxAge ? ` to ${s.maxAge}` : ''}
              </td>
              <td className="num">{s.under18 == null ? '—' : fmt(s.under18)}</td>
              <td className="num">
                {s.female == null && s.male == null
                  ? 'not reported'
                  : `${fmt(s.female)} / ${fmt(s.male)}`}
              </td>
              <td className="num">{s.interventions}</td>
            </tr>
          ))}
        </tbody>
      </table>
      {rows.length > shown.length && (
        <p className="muted" style={{ fontSize: 12, marginTop: 6 }}>
          {rows.length - shown.length} further paediatric studies not listed here.
        </p>
      )}
      <p className="muted" style={{ fontSize: 12, marginTop: 8 }}>
        The &le;18 column is the study&rsquo;s own posted baseline count, which
        is per study and not per arm. Where a study has several arms, that
        figure includes participants who never received this compound.
      </p>
    </>
  )
}

export default function SafetyStage({ stage, onOpen, ready, facts }) {
  const [axis, setAxis] = useState(null)
  const [ladder, setLadder] = useState(null)
  const [studies, setStudies] = useState(null)
  const [picked, setPicked] = useState(null)
  const [open, setOpen] = useState(null)
  const [q, setQ] = useState('')
  const [sort, setSort] = useState('rank')
  const [onlyEvidence, setOnlyEvidence] = useState(false)

  useEffect(() => {
    fetch('/data/safety/axis.json').then((r) => (r.ok ? r.json() : null))
      .then(setAxis).catch(() => setAxis(null))
    fetch('/data/safety/ladder.json').then((r) => (r.ok ? r.json() : null))
      .then(setLadder).catch(() => setLadder(null))
    fetch('/data/safety/studies.json').then((r) => (r.ok ? r.json() : null))
      .then(setStudies).catch(() => setStudies(null))
  }, [])

  const f = facts || {}
  const s = axis?.summary

  // The colour of a ladder position: green where something establishes use,
  // red for a positive statement against it, neutral for the kinds of silence.
  const regColour = (k) =>
    ESTABLISHING.has(k) ? GOOD
      : (k === 'contraindicated' || k === 'mixed_contraindicated') ? WARN : '#8c897f'
  const expColour = (k) =>
    k === 'enrolled_children' ? GOOD : k === 'no_registry_record' ? WARN : '#8c897f'

  // The age below which no approved inhibitor is authorised. Computed by the
  // export from the controls' own labels, not derived again here: two
  // independent derivations of the same threshold is two things to drift.
  const gate = s?.gateAge ?? null

  const aged = useMemo(() => (axis?.compounds || [])
    .filter((c) => c.minAge != null)
    .sort((a, b) => a.minAge - b.minAge), [axis])

  const rows = useMemo(() => {
    let out = axis?.compounds || []
    if (picked) out = out.filter((c) => c.regulatory === picked.r && c.exposure === picked.e)
    if (onlyEvidence) out = out.filter((c) => c.minAge != null || c.under18Ceiling != null)
    const needle = q.trim().toLowerCase()
    if (needle) out = out.filter((c) => c.name.toLowerCase().includes(needle))
    const by = {
      rank: (a, b) => a.rank - b.rank,
      age: (a, b) => (a.minAge ?? 99) - (b.minAge ?? 99),
      studies: (a, b) => b.paedStudies - a.paedStudies,
      ladder: (a, b) =>
        axis.orders.regulatory.indexOf(a.regulatory) -
        axis.orders.regulatory.indexOf(b.regulatory) || a.rank - b.rank,
    }
    return [...out].sort(by[sort] || by.rank)
  }, [axis, picked, q, sort, onlyEvidence])

  if (!axis) {
    return (
      <>
        <h1>{stage.title}</h1>
        <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>
        <div className="card"><p className="muted" style={{ margin: 0 }}>
          Loading the safety axis…
        </p></div>
      </>
    )
  }

  const detail = open && axis.compounds.find((c) => c.name === open)

  return (
    <>
      <h1>{stage.title}</h1>
      <p className="lede">{stage.subtitle} · Chapter {stage.chapter}</p>

      <Band hint="what this step was given">Input</Band>
      <Inputs items={[
        { n: fmt(s.compounds), k: 'ranked compounds, from step 05' },
        { n: fmt(s.labelStatements), k: 'FDA label sections classified' },
        { n: fmt(s.paediatricStudies), k: 'paediatric study records read' },
        { n: fmt(s.regulatoryReaches), k: `of ${fmt(s.compounds)} have any FDA label` },
      ]}>
        <p>
          Every compound the screen ranked enters this stage, including the
          three approved inhibitors, which are kept in as the test of the
          method: a filter that drops them is a filter that would have dropped
          the answer. Nothing is excluded here, and the two sources are asked
          independently, because a compound with no US label can still have a
          registered paediatric trial and the reverse.
        </p>
      </Inputs>

      <Band hint="three questions, each answered from one source">Analysis</Band>

      {/* ---- SO3.1 ---------------------------------------------------- */}
      <div className="card">
        <div className="k-head">What the label says · SO3.1</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          A ladder, not a score. Each label lands on exactly one position, and
          a molecule whose own labels disagree keeps the disagreement rather
          than being collapsed to a verdict: paediatric establishment attaches
          to an <em>indication</em>, so one molecule can hold an approved
          paediatric indication and a &ldquo;not established&rdquo; statement
          at the same time, and both are correct.
        </p>
        <Ladder order={axis.orders.regulatory} meaning={axis.meaning.regulatory}
          counts={s.regulatory} total={s.compounds} colour={regColour} />

        <div className="k-head" style={{ marginTop: 22 }}>
          The compounds whose labels establish an age
        </div>
        <AgeStrip rows={aged} gate={gate} />

        <Verdict label="What the label axis settles" figures={[
          { n: fmt(s.withAge), k: 'compounds with an establishing age' },
          { n: fmt(s.withAgeUnder12), k: `of those, below ${fmt(gate)} years` },
          { n: s.youngestAge === 0 ? 'birth' : fmt(s.youngestAge, 2), k: 'youngest age established' },
        ]}>
          <p>
            {fmt(s.withAgeUnder12)} of the ranked compounds carry an FDA label
            establishing paediatric use below the age at which no approved
            mutant-IDH1 inhibitor is authorised, and the youngest reaches
            {' '}{s.youngestAge === 0 ? 'birth' : `${fmt(s.youngestAge, 2)} years`}. That is the gap this thesis set
            out to find candidates for, and it is a statement about completed
            regulatory review, not about efficacy against this disease.
          </p>
        </Verdict>
        <Verdict kind="limit" figures={[
          { n: fmt(s.compounds - s.regulatoryReaches), k: 'compounds with no FDA label' },
          { n: fmt(s.regulatoryReaches), k: 'the real denominator' },
        ]}>
          <p>
            This axis is US-only. Any statement of the form &ldquo;n of the
            ranked compounds have paediatric authorisation&rdquo; has a
            denominator of {fmt(s.regulatoryReaches)}, not {fmt(s.compounds)},
            because the rest are withdrawn drugs or approved only outside the
            United States. The EMA tables would close it and were not built.
            Recorded as gap G13.
          </p>
        </Verdict>
      </div>

      {/* ---- SO3.2 ---------------------------------------------------- */}
      <div className="card">
        <div className="k-head">What the registry documents · SO3.2</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Admitted is not enrolled. A protocol that accepts children proves
          what it was allowed to do; only posted baseline characteristics show
          that anyone under 18 actually joined. The tiers below separate those
          two claims, and separate three kinds of silence, because a drug never
          studied in anyone is not in the same position as one studied only in
          adults.
        </p>
        <Ladder order={axis.orders.exposure} meaning={axis.meaning.exposure}
          counts={s.exposure} total={s.compounds} colour={expColour} />
        <Verdict label="What the registry axis settles" figures={[
          { n: fmt(s.withUnder18Count), k: 'compounds with a counted under-18 figure' },
          { n: fmt(s.withFloor), k: 'of those, from a sole-intervention study' },
          { n: fmt(s.sexSilent), k: 'have paediatric studies but posted no sex split' },
        ]}>
          <p>
            Posted baseline data is scarcer than registered intent. Where it
            exists, the count is reported twice: a ceiling over every study
            that included the compound, and a floor over studies where it was
            the only registered intervention. Only {fmt(s.withFloor)} compounds
            have the second, which is the only one attributable to the drug.
          </p>
        </Verdict>
        <Verdict kind="limit">
          <p>
            Sex disaggregation is a recorded value and never a blank:
            {' '}{fmt(s.sexReported)} compounds report a breakdown,
            {' '}{fmt(s.sexSilent)} have paediatric studies that posted none,
            and {fmt(s.noPaedStudy)} have no paediatric study to disaggregate.
            Separately, {fmt(s.exposure.paediatric_results)} compounds post
            paediatric results in a form this pipeline cannot count, reporting
            age as a continuous mean or in their own custom bands. Children
            were almost certainly enrolled in those and are not counted here.
            Recorded as gap G14.
          </p>
        </Verdict>
      </div>

      {/* ---- SO3.3 ---------------------------------------------------- */}
      <div className="card">
        <div className="k-head">The two axes together · SO3.3</div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 12px' }}>
          Crossed, not combined. There is no weighted total in this table and
          no column to sort the shortlist by, because arbitrary weights are the
          standard failure of multi-criteria screening and the objective this
          stage answers forbids them. Pick a cell to filter the list below it.
        </p>
        <CrossTab axis={axis} onPick={setPicked} picked={picked} />

        <div className="k-head" style={{ marginTop: 20 }}>
          How many compounds a line would hold
        </div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
          Cells in the configured order of evidence strength, accumulating.
          Where to stop is an authorial decision that belongs in the memoria
          with its justification, so this page draws no line.
        </p>
        <table>
          <thead>
            <tr><th>Label</th><th>Registry</th><th className="num">Adds</th>
              <th className="num">Running total</th></tr>
          </thead>
          <tbody>
            {axis.cumulative.map((c) => (
              <tr key={`${c.regulatory}-${c.exposure}`}>
                <td className="mono" style={{ fontSize: 11.5, color: regColour(c.regulatory) }}>
                  {c.regulatory}
                </td>
                <td className="mono muted" style={{ fontSize: 11.5 }}>
                  {c.exposure}
                </td>
                <td className="num">+{c.n}</td>
                <td className="num"><b>{c.cumulative}</b></td>
              </tr>
            ))}
          </tbody>
        </table>

        <Verdict label="What crossing them settles" figures={[
          { n: fmt(s.notDominated), k: `${s.notDominated === 1 ? 'compound' : 'compounds'} not dominated on the safety axis` },
          { n: fmt(s.noEvidenceEither), k: 'with no paediatric evidence from either source' },
        ]}>
          <p>
            Strict dominance on the safety axis alone leaves
            {' '}{fmt(s.notDominated)} {s.notDominated === 1 ? 'compound' : 'compounds'}
            {s.notDominated === 1
              ? ' (remifentanil, an ultra-short-acting parenteral opioid anaesthetic established from birth with a black-box warning), which sits at the extreme of an evidence-of-review axis rather than representing a chronic oral repurposing candidate. Strict dominance is therefore too narrow to guide selection, and the cross-tabulation does all the real narrowing work.'
              : ', which is a true statement about the set and too narrow to be the shortlist, so the cross-tabulation is what the shortlist is drawn from.'}
            {' '}At the other end, {fmt(s.noEvidenceEither)} compounds have nothing from either
            source: no US label and either never studied or studied only in
            adults.
          </p>
        </Verdict>
      </div>

      {/* ---- the compounds, with their evidence ----------------------- */}
      <div className="card">
        <div className="k-head">
          Every compound, with the evidence behind both verdicts
        </div>
        <p className="muted" style={{ fontSize: 12.5, margin: '6px 0 10px' }}>
          Each regulatory position was assigned by matching a pattern against
          label prose, and a pattern over prose is not evidence. Open a
          compound to read the verbatim sentence every one of its verdicts was
          made from, with its application number and effective date, and the
          studies behind its exposure tier.
        </p>
        <input className="search" value={q} onChange={(e) => setQ(e.target.value)}
          placeholder="find a compound" />
        <div className="toggles" style={{ marginBottom: 10 }}>
          <label>
            <input type="checkbox" checked={onlyEvidence}
              onChange={(e) => setOnlyEvidence(e.target.checked)} />
            only compounds with an age or a counted enrolment
          </label>
          {picked && (
            <button className="tab active" onClick={() => setPicked(null)}>
              cell: {picked.r} × {picked.e} · clear
            </button>
          )}
        </div>
        <div className="tabs">
          {[['rank', 'binding rank'], ['ladder', 'label position'],
            ['age', 'establishing age'], ['studies', 'paediatric studies']]
            .map(([k, label]) => (
              <button key={k} className={`tab ${sort === k ? 'active' : ''}`}
                onClick={() => setSort(k)}>{label}</button>
            ))}
        </div>
        <table>
          <thead>
            <tr>
              <th className="num">Rank</th><th>Compound</th>
              <th>Label says</th><th className="num">From age</th>
              <th>Registry documents</th><th className="num">Paed studies</th>
              <th className="num">&le;18 ceiling</th><th className="num">floor</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((c) => (
              <tr key={c.name} style={{ cursor: 'pointer' }}
                onClick={() => setOpen(open === c.name ? null : c.name)}>
                <td className="num">{c.rank}</td>
                <td>
                  <b style={{ color: c.control ? KNOWN : undefined }}>
                    {c.name.toLowerCase()}
                  </b>
                  {c.control && <span className="tag" style={{ marginLeft: 6 }}>IDH1 inhibitor</span>}
                  {c.withdrawn && <span className="tag warn" style={{ marginLeft: 6 }}>withdrawn</span>}
                  {c.notDominated && <span className="tag" style={{ marginLeft: 6 }}>not dominated</span>}
                </td>
                <td className="mono" style={{ fontSize: 11, color: regColour(c.regulatory) }}>
                  {c.regulatory}
                </td>
                <td className="num">{c.minAge == null ? '—' : c.minAge === 0 ? 'birth' : fmt(c.minAge, c.minAge < 1 ? 2 : 0)}</td>
                <td className="mono muted" style={{ fontSize: 11 }}>{c.exposure}</td>
                <td className="num">{c.paedStudies || '—'}</td>
                <td className="num">{c.under18Ceiling == null ? '—' : fmt(c.under18Ceiling)}</td>
                <td className="num">{c.under18Floor == null ? '—' : fmt(c.under18Floor)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        {!rows.length && (
          <p className="muted" style={{ fontSize: 12.5 }}>Nothing matches.</p>
        )}

        {detail && (
          <div className="detail" style={{ marginTop: 16 }}>
            <div style={{ display: 'flex', justifyContent: 'space-between',
              alignItems: 'baseline', gap: 10, flexWrap: 'wrap' }}>
              <div>
                <b style={{ fontSize: 15 }}>{detail.name.toLowerCase()}</b>
                <span className="muted mono" style={{ fontSize: 11.5, marginLeft: 8 }}>
                  {detail.chembl} · binding rank {detail.rank} · {detail.routes || 'route not recorded'}
                </span>
              </div>
              <button className="tab" onClick={() => setOpen(null)}>close</button>
            </div>
            <div className="stats" style={{ marginTop: 12 }}>
              <div className="stat">
                <div className="n" style={{ color: regColour(detail.regulatory), fontSize: 14 }}>
                  {detail.regulatory}
                </div>
                <div className="k">label position, over {detail.labels} label(s)</div>
              </div>
              <div className="stat">
                <div className="n">{detail.minAge == null ? '—' : detail.minAge === 0 ? 'birth' : fmt(detail.minAge, detail.minAge < 1 ? 2 : 0)}</div>
                <div className="k">{detail.ageText || 'no establishing age stated'}</div>
              </div>
              <div className="stat">
                <div className="n" style={{ fontSize: 14 }}>{detail.exposure}</div>
                <div className="k">{detail.paedStudies} paediatric studies, {detail.withResults} with results</div>
              </div>
              <div className="stat">
                <div className="n">
                  {detail.female == null ? 'not reported' : `${fmt(detail.female)} / ${fmt(detail.male)}`}
                </div>
                <div className="k">
                  F / M across {detail.sexStudies} study(s)
                  {detail.femaleSole != null && (
                    <> · sole-drug {fmt(detail.femaleSole)} / {fmt(detail.maleSole)}</>
                  )}
                </div>
              </div>
            </div>
            {detail.disagreement && (
              <p className="note" style={{ fontSize: 12.5 }}>
                Its own labels disagree: <span className="mono">{detail.disagreement}</span>.
                Paediatric establishment attaches to an indication, so this is
                not a contradiction to be resolved but a fact to be reported.
              </p>
            )}
            {detail.ageFromCombination && (
              <p className="note" style={{ fontSize: 12.5 }}>
                Its establishing age was read off a combination product&rsquo;s
                label, which may be establishing the other ingredient. Treat
                the age as unconfirmed for this molecule.
              </p>
            )}
            <div className="k-head" style={{ marginTop: 16 }}>
              What each label actually says
            </div>
            <LabelEvidence rows={ladder?.compounds?.[detail.name]} colour={regColour} />
            <div className="k-head" style={{ marginTop: 18 }}>
              The paediatric studies behind the tier
            </div>
            <StudyEvidence rows={studies?.compounds?.[detail.name]} />
          </div>
        )}
      </div>

      <SafetyPhase1 />

      <StepConclusion
        headline={
          `Of the ${fmt(s.compounds)} ranked compounds, ${fmt(s.withAgeUnder12)} ` +
          `carry an FDA label establishing paediatric use below the age at which ` +
          `no approved mutant-IDH1 inhibitor is authorised, and ` +
          `${fmt(s.noEvidenceEither)} have no paediatric evidence from either source.`
        }
        figures={[
          { n: fmt(s.withAgeUnder12), k: `labels establishing use below ${fmt(gate)} years` },
          { n: fmt(s.exposure.enrolled_children), k: 'with children counted in a posted baseline' },
          { n: fmt(s.noEvidenceEither), k: 'with nothing from either source' },
          { n: fmt(s.notDominated), k: 'not dominated on the safety axis' },
        ]}
        next={{ step: '07', slug: 'md', title: 'AI & 25 ns MD',
          ready: ready?.has('md') }}
        onOpen={onOpen}
      >
        <p>
          What goes forward is a cross-tabulation and not a ranking. The
          binding axis and the safety axis are reported beside each other, as
          the objective requires, and the compound that a reader would reach
          for first is the one that is strong on both rather than the one with
          the highest total, because there is no total. The output is a
          hypothesis set and never a treatment.
        </p>
      </StepConclusion>
    </>
  )
}
