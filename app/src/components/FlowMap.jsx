import { useLayoutEffect, useRef, useState } from 'react'
import { nodes as buildNodes, EDGES } from '../flow.js'

/*
  The study as a clickable map.

  Arrows are drawn from MEASURED box positions rather than from coordinates
  written into the file. Text wraps differently at different widths and in
  different fonts, so any hard-coded path is wrong as soon as the window
  changes size. The boxes are laid out by CSS grid, the browser decides where
  they land, and the arrows are then drawn to where they actually are.
*/
export default function FlowMap({ onOpen, ready, facts, guides }) {
  const NODES = buildNodes(facts, guides)
  const wrap = useRef(null)
  const boxes = useRef({})
  const [paths, setPaths] = useState([])
  const [size, setSize] = useState({ w: 0, h: 0 })

  useLayoutEffect(() => {
    const draw = () => {
      const root = wrap.current
      if (!root) return
      const base = root.getBoundingClientRect()
      const at = (id) => {
        const el = boxes.current[id]
        if (!el) return null
        const r = el.getBoundingClientRect()
        return {
          cx: r.left - base.left + r.width / 2,
          top: r.top - base.top,
          bottom: r.top - base.top + r.height,
        }
      }
      const next = []
      for (const [from, to] of EDGES) {
        const a = at(from); const b = at(to)
        if (!a || !b) continue
        const gap = b.top - a.bottom
        // An orthogonal path: straight down when the boxes are aligned,
        // otherwise down, across the gap, and down again.
        const d = Math.abs(a.cx - b.cx) < 2
          ? `M ${a.cx} ${a.bottom} L ${b.cx} ${b.top - 7}`
          : `M ${a.cx} ${a.bottom} L ${a.cx} ${a.bottom + gap / 2} `
            + `L ${b.cx} ${a.bottom + gap / 2} L ${b.cx} ${b.top - 7}`
        next.push({ key: `${from}-${to}`, d, faded: isTodo(to, NODES) })
      }
      setPaths(next)
      setSize({ w: base.width, h: base.height })
    }
    draw()
    const ro = new ResizeObserver(draw)
    if (wrap.current) ro.observe(wrap.current)
    window.addEventListener('resize', draw)
    return () => { ro.disconnect(); window.removeEventListener('resize', draw) }
  }, [ready, facts])

  return (
    <div className="flowmap" ref={wrap}>
      <svg className="flowlines" width={size.w} height={size.h}>
        <defs>
          <marker id="ar" viewBox="0 0 10 10" refX="9" refY="5"
            markerWidth="7" markerHeight="7" orient="auto-start-reverse">
            <path d="M 0 0 L 10 5 L 0 10 z" fill="var(--rule-strong)" />
          </marker>
          <marker id="ar-faded" viewBox="0 0 10 10" refX="9" refY="5"
            markerWidth="7" markerHeight="7" orient="auto-start-reverse">
            <path d="M 0 0 L 10 5 L 0 10 z" fill="var(--rule)" />
          </marker>
        </defs>
        {paths.map((p) => (
          <path key={p.key} d={p.d} fill="none"
            stroke={p.faded ? 'var(--rule)' : 'var(--rule-strong)'}
            strokeWidth="1.5"
            strokeDasharray={p.faded ? '4 4' : undefined}
            markerEnd={`url(#${p.faded ? 'ar-faded' : 'ar'})`} />
        ))}
      </svg>

      <div className="flowgrid">
        {NODES.map((n) => {
          const open = n.slug && ready?.has(n.slug)
          const Tag = open ? 'button' : 'div'
          return (
            <Tag key={n.id}
              ref={(el) => { boxes.current[n.id] = el }}
              className={[
                'flownode',
                n.kind ? `is-${n.kind}` : '',
                n.col === 'span' ? 'span' : `col${n.col}`,
                open ? 'open' : '',
                n.slug && !open ? 'pending' : '',
              ].join(' ')}
              onClick={open ? () => onOpen(n.slug) : undefined}
              title={open ? `Open: ${n.title}` :
                n.kind === 'todo' ? 'Not built yet' : undefined}>
              {n.step && <span className="fstep">{n.step}</span>}
              <div className="ftitle">{n.title}</div>
              {n.lines?.map((l) => (
                <div className="fline" key={l}>{l}</div>
              ))}
              {n.out && <div className="fout">{n.out}</div>}
              {open && <div className="fopen">Open this step →</div>}
            </Tag>
          )
        })}
      </div>
    </div>
  )
}

function isTodo(id, all) {
  return all.find((n) => n.id === id)?.kind === 'todo'
}
