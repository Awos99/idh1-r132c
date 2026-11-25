/*
  The three parts every step has, in the order an argument has them.

  `Band` is the divider; `Inputs` is the compact strip of what came in. The
  conclusion is not a component: it is the Verdict panels the stages already
  carry, which sit beside the evidence that earns them rather than being
  collected at the bottom away from it.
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

export function Inputs({ items }) {
  return (
    <div className="inputs">
      {items.filter(Boolean).map((i) => (
        <div className="ii" key={i.k}><b>{i.n}</b>{i.k}</div>
      ))}
    </div>
  )
}
