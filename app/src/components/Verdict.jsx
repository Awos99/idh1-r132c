/*
  A conclusion attached to the thing that establishes it.

  Every chart and table in this viewer was built to settle a question, and a
  reader who skims sees the evidence without the answer. A Verdict states the
  answer next to the evidence, labelled, so it cannot be mistaken for
  commentary and cannot be missed.

  `kind="limit"` is for a conclusion that reports a boundary rather than a
  result: what the method could not do, what was not covered. Same shape, so
  it still reads as the panel's conclusion; different colour, so a reader
  looking for the caveats finds them.

  `figures` takes [{ n, k }] pairs and renders them under the text as the
  numbers the conclusion rests on, so the claim and its support stay together.
*/
export default function Verdict({ label, kind, figures, children }) {
  return (
    <div className={`verdict ${kind === 'limit' ? 'limit' : ''}`}>
      <div className="vlabel">
        {label || (kind === 'limit' ? 'What this does not show' : 'Conclusion')}
      </div>
      <div className="vbody">{children}</div>
      {figures?.length > 0 && (
        <div className="vgrid">
          {figures.map((f) => (
            <div key={f.k}><b>{f.n}</b>{f.k}</div>
          ))}
        </div>
      )}
    </div>
  )
}
