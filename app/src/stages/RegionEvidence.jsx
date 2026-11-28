import Verdict from '../components/Verdict.jsx'
import { useEffect, useState } from 'react'

const OK = '#2A9D8F'
const BAD = '#C62828'
const INK = '#5d5c57'
const FAINT = '#cbc8bf'

/**
 * Charts are hand-written SVG rather than a plotting library.
 *
 * These are small, fixed, and must read identically in print, which is what
 * the tutor asked for: white background, no interaction needed to understand
 * them. A charting dependency would add 150 kB to render four panels.
 */

/** Horizontal bars, grouped, with a threshold line. */
function Bars({ groups, max, unit, rule }) {
  const W = 520
  const rowH = 26
  const labelW = 170
  const height = groups.reduce((n, g) => n + g.rows.length, 0) * rowH
    + groups.length * 26 + 10
  let y = 0
  return (
    <svg viewBox={`0 0 ${W} ${height}`} width="100%" role="img">
      {groups.map((g) => {
        const head = (
          <text key={`h-${g.title}`} x="0" y={y + 14} fontSize="11"
            fill={INK} fontWeight="600">{g.title}</text>
        )
        y += 26
        const bars = g.rows.map((r) => {
          const w = (r.value / max) * (W - labelW - 56)
          const yy = y
          y += rowH
          return (
            <g key={r.label}>
              <text x="0" y={yy + 14} fontSize="11" fill={INK}>{r.label}</text>
              <rect x={labelW} y={yy + 4} width={Math.max(w, 1)} height="13"
                rx="2" fill={g.colour} />
              <text x={labelW + w + 6} y={yy + 14} fontSize="11" fill={INK}>
                {r.value.toFixed(2)}{unit}
              </text>
            </g>
          )
        })
        return <g key={g.title}>{head}{bars}</g>
      })}
      {rule != null && (
        <g>
          <line x1={labelW + (rule / max) * (W - labelW - 56)} y1="0"
            x2={labelW + (rule / max) * (W - labelW - 56)} y2={height}
            stroke={FAINT} strokeDasharray="3 3" />
        </g>
      )}
    </svg>
  )
}

/** Scatter with an identity line, for two measurements of the same thing. */
function Scatter({ points, xLabel, yLabel, unit = '' }) {
  const W = 360, H = 300, pad = 46
  // Axis bounds from the bulk of the data, not its extremes. One compound
  // scores about +58 kcal/mol, a severe clash rather than a binding score,
  // and letting it set the scale compresses every other point into a corner.
  // Points outside are drawn on the edge and counted in the caption, so
  // nothing is hidden.
  const all = [...points.map((p) => p.x), ...points.map((p) => p.y)]
    .sort((a, b) => a - b)
  const q = (f) => all[Math.min(all.length - 1,
    Math.max(0, Math.round(f * (all.length - 1))))]
  const pad0 = (q(0.95) - q(0.05)) * 0.12 || 1
  const lo = q(0.05) - pad0, hi = q(0.95) + pad0
  const span = (hi - lo) || 1
  const clip = (v) => Math.min(hi, Math.max(lo, v))
  const outside = points.filter(
    (p) => p.x < lo || p.x > hi || p.y < lo || p.y > hi).length
  const sx = (v) => pad + ((v - lo) / span) * (W - pad - 12)
  const sy = (v) => H - pad - ((v - lo) / span) * (H - pad - 12)
  const ticks = [lo, lo + span / 2, hi]
  return (
    <svg viewBox={`0 0 ${W} ${H}`} width="100%" role="img">
      <line x1={sx(lo)} y1={sy(lo)} x2={sx(hi)} y2={sy(hi)}
        stroke={FAINT} strokeDasharray="4 3" />
      <line x1={pad} y1={H - pad} x2={W - 8} y2={H - pad} stroke={FAINT} />
      <line x1={pad} y1="8" x2={pad} y2={H - pad} stroke={FAINT} />
      {ticks.map((t) => (
        <g key={`x${t}`}>
          <text x={sx(t)} y={H - pad + 14} fontSize="10" fill={INK}
            textAnchor="middle">{t.toFixed(1)}</text>
          <text x={pad - 6} y={sy(t) + 3} fontSize="10" fill={INK}
            textAnchor="end">{t.toFixed(1)}</text>
        </g>
      ))}
      {points.map((p, i) => {
        const off = p.x < lo || p.x > hi || p.y < lo || p.y > hi
        return (
          <circle key={i} cx={sx(clip(p.x))} cy={sy(clip(p.y))}
            r={off ? 3 : 4} fill={p.good ? OK : BAD}
            fillOpacity={off ? 0.45 : 0.75}
            stroke={off ? BAD : 'none'} strokeDasharray={off ? '2 2' : undefined} />
        )
      })}
      {outside > 0 && (
        <text x={W - 10} y="16" fontSize="10" fill={INK} textAnchor="end">
          {outside} point{outside > 1 ? 's' : ''} beyond the axis
        </text>
      )}
      <text x={(W + pad) / 2} y={H - 6} fontSize="11" fill={INK}
        textAnchor="middle">{xLabel}{unit}</text>
      <text x="12" y={H / 2} fontSize="11" fill={INK} textAnchor="middle"
        transform={`rotate(-90 12 ${H / 2})`}>{yLabel}{unit}</text>
    </svg>
  )
}

/** Agreement against compound size: the axis the result turns on. */
function BySize({ rows, threshold }) {
  const W = 520, H = 230, pad = 48
  const hx = rows.map((r) => r.heavy)
  const lo = Math.min(...hx), hi = Math.max(...hx)
  const maxR = Math.max(...rows.map((r) => r.rmsd), threshold * 1.2)
  const sx = (v) => pad + ((v - lo) / ((hi - lo) || 1)) * (W - pad - 14)
  const sy = (v) => H - 34 - (v / maxR) * (H - 50)
  return (
    <svg viewBox={`0 0 ${W} ${H}`} width="100%" role="img">
      <line x1={pad} y1={sy(threshold)} x2={W - 14} y2={sy(threshold)}
        stroke={OK} strokeDasharray="4 3" />
      <text x={W - 14} y={sy(threshold) - 5} fontSize="10" fill={OK}
        textAnchor="end">agreement threshold {threshold} Å</text>
      <line x1={pad} y1={H - 34} x2={W - 14} y2={H - 34} stroke={FAINT} />
      <line x1={pad} y1="8" x2={pad} y2={H - 34} stroke={FAINT} />
      {rows.map((r, i) => (
        <circle key={i} cx={sx(r.heavy)} cy={sy(r.rmsd)} r="4"
          fill={r.same ? OK : BAD} fillOpacity="0.8" />
      ))}
      {[lo, Math.round((lo + hi) / 2), hi].map((t) => (
        <text key={t} x={sx(t)} y={H - 20} fontSize="10" fill={INK}
          textAnchor="middle">{t}</text>
      ))}
      {[0, maxR / 2, maxR].map((t) => (
        <text key={`y${t}`} x={pad - 6} y={sy(t) + 3} fontSize="10" fill={INK}
          textAnchor="end">{t.toFixed(0)}</text>
      ))}
      <text x={(W + pad) / 2} y={H - 4} fontSize="11" fill={INK}
        textAnchor="middle">heavy atoms</text>
      <text x="12" y={H / 2} fontSize="11" fill={INK} textAnchor="middle"
        transform={`rotate(-90 12 ${H / 2})`}>top-pose difference, Å</text>
    </svg>
  )
}

export default function RegionEvidence({ facts }) {
  const [d, setD] = useState(null)
  useEffect(() => {
    fetch('/data/validation/regions.json').then((r) => r.json())
      // Defaults for every field this component reads, so a missing or
      // partial file degrades into an empty panel rather than a crash.
      .then((j) => setD({
        within: [], across: [], comparison: [], timings: [],
        mReference: [], accept: {}, pocketResidues: 0, ...j }))
      .catch(() => setD({
        within: [], across: [], comparison: [], timings: [],
        mReference: [], accept: {}, pocketResidues: 0 }))
  }, [])
  if (!d) return <p className="muted">Loading…</p>
  if (!d.comparison.length && !d.within.length) {
    return (
      <p className="muted">
        No region evidence yet. Run{' '}
        <code>pipeline/03_validation/08_region_evidence.py</code>.
      </p>
    )
  }

  const same = d.comparison.filter((c) => c.same).length
  const n = d.comparison.length
  const frac = n ? same / n : 0
  const deltas = d.comparison
    .filter((c) => c.vinaA != null && c.vinaM != null)
    .map((c) => Math.abs(c.vinaA - c.vinaM)).sort((a, b) => a - b)
  const mid = Math.floor(deltas.length / 2)
  const median = !deltas.length ? NaN
    : deltas.length % 2 === 1 ? deltas[mid] : (deltas[mid - 1] + deltas[mid]) / 2
  const maxWithin = d.within.length ? Math.max(...d.within.map((r) => r.pocket)) : NaN
  const minAcross = d.across.length ? Math.min(...d.across.map((r) => r.pocket)) : NaN
  const redockAcc = facts?.redock?.accuracy

  const timeA = d.timings.reduce((a, t) => a + t.A, 0) / (d.timings.length || 1)
  const timeM = d.timings.reduce((a, t) => a + t.M, 0) / (d.timings.length || 1)
  const haveTimings = d.timings.length > 0

  return (
    <div style={{ display: 'grid', gap: 18 }}>
      <div className="card">
        <h2 style={{ margin: '0 0 4px', fontSize: 15 }}>
          Is region A the same as region B?
        </h2>
        <p className="muted" style={{ fontSize: 12.5, margin: '0 0 12px' }}>
          Measured, not assumed. Each pair is superposed on all shared Cα, then
          compared over the {d.pocketResidues} pocket-lining residues defined
          once on 6IO0 (with {d.sharedPocketResidues || 46} residues resolved
          in every chain because 8T7O chain B lacks the disordered 276–286 loop).
        </p>
        <Bars unit=" Å" max={3}
          groups={[
            { title: 'The two copies inside one structure', colour: OK,
              rows: d.within.map((r) => ({ label: r.label, value: r.pocket })) },
            { title: 'The same copy across two structures', colour: BAD,
              rows: d.across.map((r) => ({ label: r.label, value: r.pocket })) },
          ]} />
        <Verdict label="Conclusion · A and B are the same question"
          figures={[
            { n: Number.isFinite(maxWithin) ? `≤ ${maxWithin.toFixed(2)} Å` : '—',
              k: 'between copies, one structure' },
            { n: Number.isFinite(minAcross) ? `≥ ${minAcross.toFixed(2)} Å` : '—',
              k: 'same copy, two structures' },
            { n: redockAcc ? `${redockAcc.min.toFixed(2)}–${redockAcc.max.toFixed(2)} Å` : '—',
              k: 'what redocking can resolve' },
          ]}>
          <p>
            <strong>Within a dimer the two copies differ by less than the
              method can resolve; across structures they differ by more.</strong>{' '}
            Docking both copies therefore asks the same question twice, while
            the three structures are genuinely different questions.
          </p>
          <p>
            That is the measured basis for <strong>one sub-pocket per
              structure, and all three structures kept</strong>: three search
            regions where there were twelve.
          </p>
        </Verdict>
      </div>

      {d.mReference?.length > 0 && (
        <div className="card">
          <h2 style={{ margin: '0 0 4px', fontSize: 15 }}>
            The same answer from docking, not geometry
          </h2>
          <p className="muted" style={{ fontSize: 12.5, margin: '0 0 10px' }}>
            Each reference ligand redocked into the merged region M, which
            encloses both copies simultaneously. In the homodimers 6IO0 and
            6U4J, a top pose that lands in the opposite equivalent sub-pocket
            reports a large RMSD against its own copy label while reproducing
            the other deposited copy within 0.63 Å.
          </p>
          <table>
            <thead>
              <tr><th>Copy</th><th>Drug</th>
                <th className="num">Top pose vs own copy</th>
                <th className="num">Best of 9 vs own copy</th></tr>
            </thead>
            <tbody>
              {d.mReference.map((r) => (
                <tr key={`${r.entry}${r.copy}`}>
                  <td>{r.entry} {r.copy}</td>
                  <td>{r.drug}</td>
                  <td className="num" style={{ color: r.rmsd <= 2 ? OK : BAD }}>
                    {r.rmsd.toFixed(2)} Å
                  </td>
                  <td className="num" style={{ color: r.best <= 2 ? OK : BAD }}>
                    {r.best.toFixed(2)} Å
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
          <Verdict label="Conclusion · confirmed by docking, not only geometry"
            figures={[{ n: '0.26–0.63 Å', k: 'to the nearest equivalent copy, 4 of 4 dimer copies' }]}>
            <p>
              <strong>Given both copies at once, the search reproduces the
                crystal pose in whichever copy it lands in.</strong> The
              scoring function cannot tell the copies apart either, which is
              the same conclusion the Cα geometry reaches, reached by an
              independent route.
            </p>
            <p>
              The two apparent failures in 6IO0 A501 and 6U4J B504 are not
              failures of geometry: they land in the symmetry-equivalent copy
              of the pocket. That is why a pose rule is needed when one large
              region is used, and not when the sub-pocket boxes are separate.
            </p>
          </Verdict>
        </div>
      )}

      <div className="card">
        <h2 style={{ margin: '0 0 4px', fontSize: 15 }}>
          Can one region covering the cleft replace the boxes?
        </h2>
        <p className="muted" style={{ fontSize: 12.5, margin: '0 0 12px' }}>
          {n} library compounds, stratified by size, docked into 6IO0&rsquo;s
          box A and into its merged region M under identical settings. A
          library compound has no crystal pose, so correctness cannot be
          measured here; agreement can. The thresholds were fixed before these
          numbers existed.
        </p>

        <div className="stats" style={{ marginBottom: 14 }}>
          <div className="card stat">
            <div className="n" style={{ color: BAD }}>
              {(frac * 100).toFixed(0)}%
            </div>
            <div className="k">
              same top pose · threshold{' '}
              {((d.accept?.fraction_within_pose_rmsd ?? 0.8) * 100).toFixed(0)}%
            </div>
          </div>
          <div className="card stat">
            <div className="n" style={{ color: BAD }}>{median.toFixed(2)}</div>
            <div className="k">
              median |Δ Vina| kcal/mol · threshold{' '}
              {d.accept?.median_abs_delta_vina_kcal ?? 0.5}
            </div>
          </div>
          <div className="card stat">
            <div className="n">
              {haveTimings ? `${timeA.toFixed(0)} / ${timeM.toFixed(0)} s` : '—'}
            </div>
            <div className="k">
              mean seconds in A / in M, paired on one machine
            </div>
          </div>
        </div>

        <div style={{ display: 'grid', gap: 18,
          gridTemplateColumns: 'repeat(auto-fit, minmax(300px, 1fr))' }}>
          <div>
            <div className="k-head">Score in A against score in M</div>
            <Scatter unit=" kcal/mol" xLabel="Vina in box A" yLabel="Vina in M"
              points={d.comparison
                .filter((c) => c.vinaA != null && c.vinaM != null)
                .map((c) => ({ x: c.vinaA, y: c.vinaM, good: c.same }))} />
            <Verdict label="What this chart says">
              <p>
                Points on the dashed line would mean the two regions score a
                compound alike. <strong>They do not.</strong> A ranking built
                on one would not reproduce a ranking built on the other, which
                is the whole purpose a search region serves.
              </p>
            </Verdict>
          </div>
          <div>
            <div className="k-head">Agreement against compound size</div>
            <BySize rows={d.comparison} threshold={d.accept?.pose_rmsd_A ?? 2} />
            <Verdict label="What this chart says">
              <p>
                Green agrees, red does not. <strong>The few that agree sit at
                  the large end.</strong> A compound big enough to fill the
                box is constrained by it; a small one is free to settle
                anywhere in six times the volume, which is most of the
                library.
              </p>
            </Verdict>
          </div>
        </div>

        <Verdict label="Conclusion · one big region cannot replace the boxes"
          figures={[
            { n: `${(frac * 100).toFixed(0)}%`,
              k: `same top pose · threshold ${((d.accept?.fraction_within_pose_rmsd ?? 0.8) * 100).toFixed(0)}%` },
            { n: String(d.comparison.length), k: 'library compounds tested' },
            ...(haveTimings
              ? [{ n: `${((timeM / timeA - 1) * 100).toFixed(0)}%`,
                   k: 'extra cost for M, so cost does not decide it' }]
              : []),
          ]}>
          <p>
            <strong>M does not replace the boxes, and it fails the test it was
              given before the numbers existed.</strong> The five reference
            ligands suggested it might, reproducing their crystal poses in M.
            Twenty library compounds say otherwise.
          </p>
          <p>
            The difference between those two answers is the finding: the
            reference ligands <em>bind</em>, so they find the same place in
            either region. A library compound mostly does not bind, has no
            strongly preferred site, and in six times the volume it settles
            wherever the search takes it. <strong>M discriminates well exactly
              where discrimination is not needed, and poorly where it is.</strong>
          </p>
          <p>
            Cost does not rescue it either way. Paired on the same machine M
            costs{' '}
            {haveTimings ? `${((timeM / timeA - 1) * 100).toFixed(0)}% more than` : 'about the same as'}{' '}
            A per compound, because the search&rsquo;s cost follows
            exhaustiveness and rotatable bonds rather than the volume of the
            box. The decision rests on agreement, not on price.
          </p>
        </Verdict>
      </div>

      <div className="card">
        <div className="k-head">Every compound in the comparison</div>
        <table style={{ marginTop: 8 }}>
          <thead>
            <tr><th>Compound</th><th className="num">Heavy</th>
              <th className="num">Top-pose Δ</th>
              <th className="num">Vina A</th><th className="num">Vina M</th>
              <th></th></tr>
          </thead>
          <tbody>
            {[...d.comparison].sort((a, b) => a.heavy - b.heavy).map((c) => (
              <tr key={c.id}>
                <td>
                  {c.name || c.id}
                  {c.placeableInA === false && (
                    <span className="tag warn" style={{ marginLeft: 6 }}>&gt; side A</span>
                  )}
                </td>
                <td className="num">{c.heavy}</td>
                <td className="num">{c.rmsd.toFixed(2)} Å</td>
                <td className="num">{c.vinaA?.toFixed(2)}</td>
                <td className="num">{c.vinaM?.toFixed(2)}</td>
                <td className="num" style={{ color: c.same ? OK : BAD }}>
                  {c.same ? 'same' : 'different'}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  )
}
