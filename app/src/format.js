// Round the decimal values in the export consistently, including halfway cases.
export function fmt(v, d = 0) {
  return v == null ? '—' : Number(v).toLocaleString('en-GB', {
    minimumFractionDigits: d,
    maximumFractionDigits: d,
  })
}
