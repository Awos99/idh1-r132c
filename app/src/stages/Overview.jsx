import { useEffect, useState } from 'react'
import FlowMap from '../components/FlowMap.jsx'
import Verdict from '../components/Verdict.jsx'
import AttritionFunnel from '../components/AttritionFunnel.jsx'

const KNOWN = '#1F4E79'
const GOOD = '#2A9D8F'
const AMBER = '#B26A00'

/*
  The home page: the whole study as one clear story, accessible to both
  technical and non-technical readers.
*/
export default function Overview({ onOpen, ready, facts }) {
  const f = facts || {}
  const [md, setMd] = useState(null)

  useEffect(() => {
    fetch('/data/screen/phase2_md.json')
      .then((r) => (r.ok ? r.json() : null))
      .then(setMd)
      .catch(() => {})
  }, [])

  const num = (v, d = 0) => (v == null ? '…' : Number(v).toFixed(d))

  return (
    <>
      <h1>Repurposing approved drugs for mutant IDH1 R132C</h1>
      <p className="lede">
        A step-by-step virtual screen of{' '}
        <b>{f.library?.substances?.toLocaleString() ?? '2,066'} approved medicines</b>{' '}
        for childhood enchondromatosis (Ollier disease &amp; Maffucci syndrome),
        combining 3D docking, water-box physics simulations, and paediatric safety records.
      </p>

      <div className="card" style={{ marginBottom: 18 }}>
        <div className="k-head">In plain English: what this study does</div>
        <p style={{ margin: '6px 0 10px' }}>
          Enchondromatosis causes multiple cartilage tumours in growing bones and is
          driven by a single mutation (<b>R132C</b>) in the enzyme <b>IDH1</b>.
          Three drugs are already approved to switch off mutant IDH1 via a side
          ("allosteric") pocket, but none is approved for children under 12 — the
          exact age when these tumours form.
        </p>
        <p style={{ margin: 0 }} className="muted">
          Instead of inventing a brand-new chemical from scratch, we tested every
          existing approved drug in 3D against that off-switch pocket, checked whether
          the best fits <b>actually stay locked in place</b> during a realistic 25-nanosecond
          simulation in warm salty water, and separately reviewed each drug&rsquo;s
          <b> paediatric regulatory and clinical-trial safety record</b>.
        </p>
      </div>

      <AttritionFunnel
        title="Master funnel: what stays in and why drugs are excluded at each step"
        subtitle="Click any step to open its detailed evidence. Numbers on the right show exactly how many drugs dropped out and why."
        onOpen={onOpen}
        steps={[
          {
            label: '1 · Approved drugs docked in 3D',
            note: 'ChEMBL approved library across 3 pockets',
            n: f.library?.substances ?? 2066,
            reason: 'starting library (all approved small-molecule drugs)',
            slug: 'library',
          },
          {
            label: '2 · Top docking pool examined in depth',
            note: 'Ranked by ChEMBL-validated consensus score',
            n: 400,
            dropped: (f.library?.substances ?? 2066) - 400,
            reason: 'lower consensus docking score (below top-400 depth)',
            slug: 'screening',
          },
          {
            label: '3 · Chemically valid 3D poses',
            note: 'PoseBusters bond, ring & clash checks',
            n: 399,
            dropped: 1,
            reason: 'failed PoseBusters physical geometry check',
            slug: 'screening',
          },
          {
            label: '4 · Inside the allosteric pocket (≥12 contacts)',
            note: 'Site rule + minimum pocket-contact floor',
            n: 369,
            dropped: 30,
            reason: '24 outside allosteric pocket + 6 too few pocket contacts (<12)',
            slug: 'screening',
          },
          {
            label: '5 · Official shortlisted candidate pool',
            note: 'Carried independently into MD & Child Safety',
            n: 100,
            dropped: 269,
            reason: 'below top-100 shortlist cut',
            accent: true,
            slug: 'screening',
          },
          {
            label: '6a · Physics branch: 25 ns water MD cohort (Step 07)',
            note: '3 controls + 15 top clean oral (Step 05) + 4 paediatric <12 y (Step 06)',
            n: md?.counts?.total ?? 22,
            dropped: 78,
            reason: 'outside the locked 22-drug MD budget cohort',
            slug: 'md',
          },
          {
            label: '6b · Confirmed stable in 25 ns water MD (Step 07)',
            note: '≤2.5 Å movement · olutasidenib & ivosidenib rescued',
            n: md?.counts?.stable ?? 15,
            dropped: (md?.counts?.total ?? 22) - (md?.counts?.stable ?? 15),
            reason: '5 moderate drift (2.5–4.0 Å) + 2 unstable >4 Å (primaquine, famotidine)',
            accent: true,
            slug: 'md',
          },
          {
            label: '7 · Paediatric <12 y chronic-daily + MD stable',
            note: 'AMLODIPINE (age 6+) & VALACYCLOVIR (age 2+)',
            n: 2,
            dropped: 98,
            reason: 'from 100: −80 no FDA <12 y approval, −1 zero trials, −15 acute/black-box/toxicity, −2 not MD-stable',
            highlight: true,
            slug: 'report',
          },
        ]}
      />

      <Verdict
        label="Key numbers across the full study"
        figures={[
          { n: f.library?.substances?.toLocaleString() ?? '2,066', k: 'approved drugs tested in 3D' },
          { n: '100', k: 'shortlisted candidates (12.4× enrichment)' },
          {
            n: md ? `${md.counts.stable} / ${md.counts.total}` : '15 / 22',
            k: 'confirmed stable in 25 ns water simulations',
          },
          { n: '2', k: 'paediatric <12 y chronic-daily drugs stable in MD' },
        ]}
      >
        <p>
          <strong>1. Where we searched (Steps 01–04):</strong> Out of{' '}
          {num(f.regions?.built)} candidate pocket boxes built across{' '}
          {num(f.regions?.entries)} crystal structures, geometric validation showed
          that searching <strong>{num(f.regions?.screened)} regions</strong> (one per
          structure) is sufficient. An independent benchmark of 50 known IDH1-R132C
          inhibitors confirmed that a 50/50 consensus neural score recovers real
          actives <strong>12.4× better than random</strong> in the top 1%.
        </p>
        <p>
          <strong>2. Docking shortlist &amp; child safety (Steps 05–06):</strong>{' '}
          Step 05 narrows all {f.library?.substances?.toLocaleString() ?? '2,066'}{' '}
          approved drugs to an official <strong>100-drug allosteric shortlist</strong>{' '}
          (sparing healthy wild-type IDH1). Step 06 then profiles all 100 drugs
          independently on US FDA, EU EMA, and ClinicalTrials.gov records, finding{' '}
          <strong>20 drugs approved below age 12</strong> (4 chronic daily with no
          black-box warning).
        </p>
        <p>
          <strong>3. Physics in water &amp; final candidates (Steps 07–08):</strong>{' '}
          Step 07 tests a locked <strong>22-drug focus cohort</strong> (3 controls +
          15 top oral from Step 05 + 4 paediatric &lt;12 y from Step 06) in 25 ns
          explicit-solvent Molecular Dynamics, confirming{' '}
          <strong>{md ? md.counts.stable : 15} / {md ? md.counts.total : 22} stable binders</strong>{' '}
          (rescuing <b>olutasidenib</b> at 1.28 Å and <b>ivosidenib</b> at 2.12 Å,
          while catching 2 unstable false positives). Step 08 presents all three axes
          side by side, highlighting top blind oral hits and the 2 paediatric &lt;12 y
          chronic-daily drugs confirmed MD-stable (<b>amlodipine</b> and <b>valacyclovir</b>).
        </p>
      </Verdict>

      <div className="band" style={{ marginTop: 28 }}>
        <span className="bnum">Follow the 8 steps</span>
        <span className="brule" />
        <span className="bhint">click any box below (or in the sidebar) to explore that step</span>
      </div>

      <FlowMap onOpen={onOpen} ready={ready} facts={facts} />
    </>
  )
}
