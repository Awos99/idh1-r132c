/*
  The three parts every step has, in the order an argument has them.

  `Band` is the divider; `Inputs` is the compact strip of what came in;
  `StepConclusion` is the single box a step ends on.

  Two kinds of conclusion coexist deliberately. The `Verdict` panels inside
  the analysis answer one panel's question and sit beside the chart or table
  that earns them, because a conclusion separated from its evidence is just an
  assertion. `StepConclusion` is different: it is the ONE thing the step hands
  to the next step, stated plainly enough to be read on its own, and it closes
  the page so nobody has to assemble it from the panels above.
*/
export function Band({ children, hint }) {
  return (
    <div className="band">
      <span className="bnum">{children}</span>
      <span className="brule" />
      {hint && <span className="bhint">{hint}</span>}
    </div>
  )
}

/**
 * The box a step opens on.
 *
 * Given the same weight as `StepConclusion` on purpose: a step is bookended
 * by what it was handed and what it concluded, and the analysis sits between
 * them. Different fill, so the two are told apart at a glance rather than
 * read to find out which is which.
 */
export function Inputs({ items, children }) {
  return (
    <div className="stepstart">
      <div className="inputs">
        {items.filter(Boolean).map((i) => (
          <div className="ii" key={i.k}><b>{i.n}</b>{i.k}</div>
        ))}
      </div>
      {children && <div className="ssbody">{children}</div>}
    </div>
  )
}

/**
 * The box a step ends on.
 *
 * `headline` is one sentence and should survive being read alone, with no
 * numbers the reader has to hold in their head. `figures` carries the numbers.
 * `next` names the step this one feeds, which is what turns a list of pages
 * back into the flow the map draws.
 */
export function StepConclusion({ headline, children, figures, next, onOpen,
                                onFigure }) {
  return (
    <>
      <Band hint={next ? `what this hands to step ${next.step}` : undefined}>
        Conclusion
      </Band>
      <div className="stepend">
        <p className="seheadline">{headline}</p>
        {children && <div className="sebody">{children}</div>}
        {figures?.length > 0 && (
          <div className="sefigs">
            {figures.map((f) => (
              f.open && onFigure ? (
                // The figure IS the link to how it was built. These used to
                // be a separate row of cards at the top of the page, which
                // put the step's results before its inputs and printed every
                // number twice.
                <button key={f.k} className="sefig-open"
                  onClick={() => onFigure(f.open)}
                  title={`How ${f.k} was built`}>
                  <b>{f.n}</b>{f.k}
                  <span className="sefig-more">how this was built →</span>
                </button>
              ) : (
                <div key={f.k}><b>{f.n}</b>{f.k}</div>
              )
            ))}
          </div>
        )}
        {next && (
          <div className="senext">
            {next.ready && onOpen ? (
              <button onClick={() => onOpen(next.slug)}>
                Next · {next.title} →
              </button>
            ) : (
              <span className="muted">Next · {next.title} (not built yet)</span>
            )}
          </div>
        )}
      </div>
    </>
  )
}
