import { useEffect, useState } from 'react'

// Project the deposited backbone onto the z/y plane. Keep gaps in the chain
// and distinguish the actual bound molecule from the protein trace.
function project(text, ligand) {
  const chains = new Map()
  const atoms = []
  const points = []
  for (const line of text.split('\n')) {
    const backbone = line.startsWith('ATOM  ') && line.slice(12, 16).trim() === 'CA'
    const bound = line.startsWith('HETATM') && line.slice(17, 20).trim() === ligand
    if ((!backbone && !bound) || !' A'.includes(line[16])) continue
    const [x,y,z] = [30,38,46].map(i => Number(line.slice(i, i + 8)))
    points.push([z,-y])
    if (bound) { atoms.push([z,-y]); continue }
    const chain = line[21]
    if (!chains.has(chain)) chains.set(chain, [])
    chains.get(chain).push({x, y, z})
  }
  if (!atoms.length || !chains.size) throw Error()
  const [xs,ys] = [0,1].map(i => points.map(p => p[i]))
  const min = a => Math.min(...a) - 3
  const side = a => Math.max(...a) + 3 - min(a)
  const paths = Array.from(chains.values(), chain => chain.map(({x,y,z}, i) => {
    const prev = chain[i-1]
    if (!prev || Math.hypot(x-prev.x, y-prev.y, z-prev.z) > 4.5) return `M${z} ${-y}`
    return `L${z} ${-y}`
  }).join(' '))
  return { paths, atoms, box: [min(xs), min(ys), side(xs), side(ys)].join(' ') }
}

export default function ProteinTrace() {
  const [structure, show] = useState()
  useEffect(() => {
    const controller = new AbortController()
    async function read(path) {
      const r = await fetch('./data/receptors/' + path, { signal: controller.signal })
      if (!r.ok) throw Error()
      return r
    }
    async function load() {
      const data = await (await read('receptors.json')).json()
      const primary = data.entries.find(e => e.role === 'primary')
      const pdb = await (await read(`structures/${primary.id}.pdb`)).text()
      show({ ...project(pdb, primary.ligand), id: primary.id.toUpperCase() })
    }
    load().catch(() => { if (!controller.signal.aborted) show(null) })
    return () => controller.abort()
  }, [])
  if (!structure) return <p role="status">{structure === null ? 'Protein preview unavailable' : 'Drawing the protein…'}</p>
  return <figure className="protein-trace">
    <svg viewBox={structure.box} role="img" aria-label="Two halves of IDH1 with bound molecules where the halves meet">
      {structure.paths.map((d,i) => <path key={i} d={d} stroke={i ? 'var(--good)' : 'var(--accent)'}
        fill="none" strokeWidth=".83" opacity=".8" strokeLinejoin="round"/>)}
      {[1.95, 1.28].map(r => <g key={r} fill={r > 1.5 ? 'var(--surface)' : '#eb761f'}>
        {structure.atoms.map(([x,y],i) => <circle key={i} cx={x} cy={y} r={r}/>)}
      </g>)}
    </svg>
    <figcaption>Blue and green trace the two halves of IDH1. Orange marks two copies of a molecule between them in structure {structure.id}.</figcaption>
  </figure>
}
