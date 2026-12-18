/*
  Reusable horizontal attrition funnel showing:
    - What remains at each step (bar + exact count)
    - How many were excluded and the plain-English reason why
  Designed so non-technical readers can follow every single drop-off without
  guessing why drugs were left out.
*/

const KNOWN = 'var(--accent)'
const GOOD = 'var(--good)'
const WARN = 'var(--danger)'

export default function AttritionFunnel({ title, subtitle, steps, onOpen }) {
  if (!steps?.length) return null
  const maxN = Math.max(...steps.map((s) => s.n), 1)

  return (
    <div className="card" style={{ marginBottom: 18 }}>
      {title && <div className="k-head" style={{ color: 'var(--ink)', fontSize: 12.5 }}>{title}</div>}
      {subtitle && (
        <p className="muted" style={{ fontSize: 12, margin: '4px 0 12px' }}>
          {subtitle}
        </p>
      )}
      <div style={{ display: 'flex', flexDirection: 'column', gap: 8 }}>
        {steps.map((s, idx) => {
          const ratio = maxN > 30
            ? Math.log10(Math.max(1, s.n) + 1) / Math.log10(maxN + 1)
            : s.n / maxN
          const pct = Math.max(4, Math.round(ratio * 100))
          const barColor = s.highlight ? GOOD : s.accent ? KNOWN : '#475569'
          const clickable = Boolean(s.slug && onOpen)

          return (
            <div
              key={idx} className="funnel-row"
              onClick={clickable ? () => onOpen(s.slug) : undefined}
              style={{
                display: 'grid',
                gridTemplateColumns: 'minmax(160px, 1.35fr) minmax(150px, 1.35fr) minmax(190px, 1.6fr)',
                gap: 12,
                alignItems: 'center',
                padding: '9px 12px',
                borderRadius: 8,
                background: s.highlight
                  ? 'var(--good-soft)'
                  : s.accent
                    ? 'var(--accent-soft)'
                    : 'var(--surface-tint)',
                border: s.highlight
                  ? `1.5px solid ${GOOD}`
                  : s.accent
                    ? `1px solid ${KNOWN}`
                    : '1px solid var(--rule)',
                cursor: clickable ? 'pointer' : 'default',
              }}
            >
              {/* Left: step label */}
              <div>
                <div style={{ fontSize: 12.5, fontWeight: s.highlight ? 700 : 600, color: 'var(--ink)' }}>
                  {s.label}
                </div>
                {s.note && (
                  <div className="muted" style={{ fontSize: 11, lineHeight: 1.3 }}>
                    {s.note}
                  </div>
                )}
              </div>

              {/* Middle: proportional bar + count left */}
              <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
                <div style={{
                  flex: 1,
                  height: 14,
                  background: 'var(--rule)',
                  borderRadius: 4,
                  overflow: 'hidden',
                }}>
                  <div style={{
                    width: `${pct}%`,
                    height: '100%',
                    background: barColor,
                    borderRadius: 4,
                  }} />
                </div>
                <span className="mono" style={{
                  minWidth: 46,
                  textAlign: 'right',
                  fontSize: 13,
                  fontWeight: 700,
                  color: s.highlight ? GOOD : 'var(--ink)',
                }}>
                  {s.n.toLocaleString()}
                </span>
              </div>

              {/* Right: exact drop-off + reason */}
              <div style={{ fontSize: 11.5, lineHeight: 1.35 }}>
                {s.dropped != null && s.dropped > 0 ? (
                  <>
                    <span style={{ color: WARN, fontWeight: 700 }}>
                      &minus;{s.dropped.toLocaleString()}
                    </span>{' '}
                    <span className="muted">{s.reason}</span>
                  </>
                ) : (
                  <span className="muted">{s.reason || 'starting pool'}</span>
                )}
              </div>
            </div>
          )
        })}
      </div>
    </div>
  )
}
