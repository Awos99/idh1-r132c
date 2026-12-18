// Explanations interpret the same snapshot as the detailed panels.
// In each part, the last sentence tells readers what to look for in the evidence.
export const count = n => n.toLocaleString('en-GB')
export const names = rows => new Intl.ListFormat('en-GB').format(
  rows.map(({ pref_name: name }) => name[0] + name.slice(1).toLowerCase()))

export function selectedPockets(regions) {
  const entries = code => new Intl.ListFormat('en-GB').format(
    regions.filter(r => r.region === code).map(r => r.entry))
  return `We searched side pocket A in ${entries('A')} and the central pocket X in ${entries('X')}.`
}

function part(id, label, title, explanation, reading) {
  return { id, label, title, explanation, reading }
}

export function studyGuide(f) {
  const { regions, library, placement, redock, screen, safety, report, groups, boltz } = f
  const { counts, protocol } = f.md
  const wt = f.screenAudit.wtCounterdock
  const { enrichment } = f.validationAudit
  const controls = groups.approved_control.filter(c => c.stability_tier === 'stable')
  const built = library.substances - library.excludedSubstances
  const age = safety.gateAge
  const sexCounts = f.reportData.compounds.reduce((sum, d) => sum + d.sexStudies, 0)
  const paediatric = groups.secondary_paediatric_sub12
  const drift = paediatric.filter(d => d.stability_tier === 'moderate_drift')
  const unstable = paediatric.filter(d => d.stability_tier === 'unstable')
  return {
    receptors: {
      question: 'Where could a drug attach to IDH1?',
      why: 'The R132C change makes IDH1 produce a substance called D-2HG. In animal studies, D-2HG disrupted the way cartilage cells mature. We looked for a pocket where a drug might attach to slow D-2HG production while leaving normal IDH1 working.',
      parts: [
        part('structure', 'Protein', 'Look at the protein in 3D',
          `A molecule already sitting between the two halves of IDH1 marked the pocket. We compared ${regions.entries} structures. One had the R132C change common in Ollier disease. The others had a related change, R132H.`,
          'Rotate the protein and select a molecule. Orange marks a molecule found in the structure. Red marks the position that changes in the mutant.'),
        part('alignment', 'Shapes', 'Compare the shapes of the pocket',
          'We lined up the structures to see what moved. The pocket varied more between structures than between the two matching halves of one structure.',
          'The table measures how far matching points moved after alignment. A smaller value in ångströms (Å) means a closer match.'),
        part('boxes', 'Search areas', 'Mark possible search areas',
          'We drew boxes around the two side pockets and the central position, then a larger box covering all three. Each box tells the software where it can try placing a drug.',
          'A and B mark matching side pockets, X marks the centre and M covers them all. Switch structures to see how much room each box leaves.'),
      ],
      result: `We kept all ${regions.entries} structures and marked ${regions.built} possible search areas. To decide which areas to use, we first needed to know the sizes and shapes of the drugs.`,
    },
    library: {
      question: 'Which medicines could we test on a computer?',
      why: 'We started with approved medicines because they already have a record of use in people. We included drugs used only in adults so we could assess predicted binding and evidence in children separately.',
      parts: [
        part('attrition', 'Preparation', 'Count each drug once',
          `We started with ${count(library.raw)} approval records from ChEMBL, a database of chemicals and medicines. We combined duplicates and kept individual molecules we could model, leaving ${count(library.substances)} distinct drugs.`,
          'A parent is a distinct drug. Follow the counts down the table. They rise again when the unit changes from drugs to possible forms.'),
        part('browse', 'Drug forms', 'Build the possible 3D forms',
          `We modelled different charges and arrangements of atoms at pH ${f.protonation.ph}, an estimate of acidity inside a cartilage cell. We could build ${count(library.with3d)} forms covering ${count(built)} drugs. A missing model means we could not test that form.`,
          'Search by drug name. Entries with the same parent belong to one drug. Select a row to inspect the charge and rotate the model.'),
        part('crystal', 'Shape check', 'Check the shapes against measurements',
          'We compared modelled molecules with their shapes in measured protein structures. The checks preserved the arrangement of atoms, even when flexible parts pointed in different directions.',
          'Overlay the shapes. The closest shape shows whether preparation could produce the measured shape. The shape we kept was only a starting point for the search.'),
      ],
      chart: ['From records to drugs', [['Approval records', library.raw], ['Distinct drugs', library.substances], ['Drugs with 3D models', built]]],
      note: 'One drug can contribute several 3D forms, but it gets only one place in the final ranking.',
      result: `We had 3D models for ${count(built)} drugs. Next we checked which search areas gave them enough room to move.`,
    },
    regions: {
      question: 'Do we need to search every box?',
      why: 'Docking means trying different positions and orientations of a drug inside a protein pocket. Each predicted arrangement is called a pose. We tested whether a simpler search would give the same poses.',
      parts: [
        part('symmetry', 'Matching sides', 'Compare the two sides',
          `The two side pockets were so similar that we could skip the second copy. ${selectedPockets(placement.regions)}`,
          'Compare the two sets of bars. Shorter bars mean more similar pockets. The first set compares sides within a structure, the second compares different structures.'),
        part('merged', 'Larger box', 'Try one large box',
          `We repeated the search for ${f.merged.compounds} drugs of different sizes. The large box agreed with the focused search for only ${f.merged.agreed}. That fell below our ${Math.round(100*f.merged.threshold)}% target.`,
          'A point close to the diagonal means the scores agree. Similar scores can still hide different poses, so check the position differences too.'),
        part('fit', 'Space to fit', 'Check which forms fit',
          `We compared each form’s length with the width of each box. ${count(placement.inNoRegion)} forms were too long for every box. Other forms of the same drug could still fit.`,
          'Each row counts forms that fit one box. Adding the rows counts docking runs, because one form can fit several boxes.'),
      ],
      chart: ['Did the top poses agree?', [['Agreed', f.merged.agreed], ['Disagreed', f.merged.compounds - f.merged.agreed]]],
      note: 'Disagreement tells us that the search area matters. It cannot tell us which pose is correct.',
      result: `We chose ${regions.screened} focused regions and planned ${count(placement.runs)} docking runs. Before trusting the results, we tested the method on examples with known answers.`,
    },
    validation: {
      question: 'How much can we trust the predictions?',
      why: 'We tested two different abilities. Can the software put a molecule back where researchers saw it? Can it also bring known inhibitors, molecules that slow the protein down, towards the top of a list?',
      parts: [
        part('redock', 'Known poses', 'Put known molecules back',
          `We removed molecules from measured structures and asked the software to put them back. It recovered ${redock.copiesOk} of ${redock.copies} positions. It missed the pose of ${redock.drugsBadNames.join(', ')}.`,
          'Compare the predicted and measured molecules. RMSD measures their average positional difference. A smaller value means closer agreement.'),
        part('benchmark', 'Ranking', 'See what rises to the top',
          `We mixed ${enrichment.activesR132C} known inhibitors with ${enrichment.matchedLibraryDecoys} similar comparison drugs. The top 1% contained ${Number(f.consensus.ef_1pct).toFixed(1)} times the share of inhibitors expected by chance.`,
          'EF1% measures enrichment at the top of the list. Look at the results for other comparison groups, then see how repeated runs with different random starts changed the order.'),
        part('diagnostics', 'Limitations', 'Investigate the missed pose',
          'A more thorough search found a pose close to the measured one, but the software still placed other poses above it. Trying more positions could not fix the ranking.',
          'The settings change how many poses the software tries. Cross-docking uses a protein structure that originally held another molecule. Both checks expose limits of the method.'),
      ],
      chart: ['Known positions recovered', [['Close to the measured pose', redock.copiesOk], ['Missed', redock.copies - redock.copiesOk]]],
      note: 'A drug can score well even when its predicted position is wrong. The two tests answer different questions.',
      result: 'The method helped us find promising groups of drugs. Repeated runs changed the order, so small differences in rank cannot tell us which drug is better.',
    },
    screening: {
      question: 'How did we narrow the list?',
      why: `We tried ${count(screen.substances)} drugs in the selected regions, including drugs with no record of use in children. A high score alone could come from an unrealistic pose or a molecule sitting in the wrong place.`,
      parts: [
        part('diagnostics', 'Scores', 'Combine two scores',
          'We gave two scoring methods equal weight. This helped keep tiny molecules that barely touched the pocket from dominating the list. We also checked how size and charge affected scores.',
          'A percentile tells you how a drug compares with the others. Open the size and charge check to see whether larger molecules tended to score better.'),
        part('overview', 'Filters', 'Check the predicted positions',
          `We inspected the top ${f.plaus.depth} drugs for impossible shapes and contact with the pocket. ${f.sites.pool} passed the checks. We took the first ${screen.shortlist} forward for detailed review.`,
          'Read the counts from top to bottom. The last reduction reflects how many drugs we could review, rather than a biological threshold.'),
        part('shortlist', 'Normal IDH1', 'Compare with unchanged IDH1',
          `We tried the shortlist against a closed shape of the normal protein. ${wt.positiveClashes} of ${wt.nAssessed} drugs appeared to clash with it. Other shapes of normal IDH1 remain possible.`,
          'Wild type means the unchanged protein. A clash in this one structure cannot establish that the drug acts only on the mutant.'),
      ],
      chart: ['Distinct drugs', [['Docked', screen.substances], ['Inspected closely', f.plaus.depth], ['Passed pose checks', f.sites.pool], ['Shortlisted', screen.shortlist]]],
      note: 'The shortlist included all the reference inhibitors, even one whose own protein structure we left out of the search. That helped us judge whether the method worked.',
      result: `We carried all ${screen.shortlist} drugs into the review of evidence in children, regardless of rank.`,
    },
    safety: {
      question: 'What evidence do we have for safety in children?',
      why: `A child with Ollier disease might need treatment for years while their bones grow. We asked which medicines had evidence below age ${age}, how long children had taken them and which risks would matter over time.`,
      parts: [
        part('audits', 'Sources', 'Check labels and trial records',
          `We matched ${safety.regulatoryReaches} drugs to US labels and ${f.safetyAudit.ema.totalMatched} to European records. We also checked ClinicalTrials.gov. Allowing children to join a trial does not tell us how many took part.`,
          'FDA and EMA are the US and European medicines regulators. Read the label and trial columns separately. An empty record leaves uncertainty about what happened.'),
        part('explore', 'Individual drugs', 'Check the evidence drug by drug',
          `Of the ${safety.compounds} shortlisted drugs, ${safety.withAgeUnder12} had a US label covering some use below age ${age}. For ${safety.noEvidenceEither} drugs, neither US labels nor the registry gave us evidence in children.`,
          'Select a drug to read the original wording. Check who took part in trials and whether children were actually enrolled.'),
        part('duration', 'Longer use', 'Distinguish a short course from longer use',
          `We found ${report.chronicPlausible} oral drugs with child studies, no boxed or major organ warning in our review and some experience with repeated use. That experience could come from adults. We called this group Tier 1.`,
          'The bars start at the youngest labelled age. They say nothing about duration. Open the groups below to see why some drugs warranted closer study.'),
      ],
      chart: ['Evidence in children', [['Shortlist', safety.compounds], [`Labelled use below ${age}`, safety.withAgeUnder12], ['Tier 1', report.chronicPlausible]]],
      note: `${count(safety.paediatricStudies - sexCounts)} of ${count(safety.paediatricStudies)} paediatric study records lacked separate female and male counts. This makes it hard to judge how well the evidence represents both girls and boys.`,
      result: `Only ${report.chronicPlausible} drugs met our criteria for investigating longer use. Approval for a short course in another condition leaves long-term safety in children with Ollier disease unresolved. We took all ${report.chronicPlausible} into simulations.`,
    },
    md: {
      question: 'Did the drugs hold their predicted positions?',
      why: 'Docking gives a still picture. We also let the protein, drug and surrounding water move in a computer simulation to see whether the predicted pose held up.',
      parts: [
        part('selection', 'Selection', 'Choose what to simulate',
          `We included ${groups.secondary_paediatric_sub12.length} Tier 1 drugs, ${groups.primary_blind_go2.length} oral drugs chosen without using paediatric safety to rank them and ${groups.approved_control.length} known inhibitors for comparison. We chose the groups before running any simulations.`,
          'The comparison drugs are controls. They help us interpret the test and are counted separately from the new candidates.'),
        part('ai', 'AI check', 'Ask a second model to predict the fit',
          `We directed an AI model called Boltz-2 towards the pocket in a separate check of ${boltz.n} molecules. It ranked a known inhibitor last. We used the model as a check and kept its scores out of the ranking.`,
          'This check predicted the drug and protein together. Compare the geometry checks before and after the model adjusted the structures. The AI group includes one extra comparison drug that acts mainly on a related protein, IDH2.'),
        part('movement', 'Movement', 'Track movement in water',
          `We ran one ${protocol.production_ns}-nanosecond simulation per drug. Over the final ${protocol.analysis_window_ns[1]-protocol.analysis_window_ns[0]} nanoseconds, ${counts.stable} of ${counts.total} poses stayed within the study’s movement limits.`,
          'Molecular dynamics (MD) simulates atomic motion. Select a drug in the plot to see how far it moved from its starting pose. A nanosecond is a billionth of a second.'),
      ],
      chart: ['Simulated positions', [['Stable', counts.stable], ['Moderate drift', counts.moderate_drift], ['Unstable', counts.unstable]]],
      note: `The stable group includes ${controls.length} controls. A drug can stay in place for this short simulation without blocking the protein in a cell.`,
      result: `Among the ${paediatric.length} Tier 1 medicines, ${names(f.trackA)} held their predicted positions. ${names(drift)} drifted and ${names(unstable)} shifted enough to count as unstable. Another ${f.trackB.length} oral drugs stayed stable in the group selected independently of paediatric safety.`,
    },
    report: {
      question: 'Which drugs merit further testing for childhood Ollier disease?',
      why: 'A strong prediction cannot outweigh a serious safety warning. We kept three questions separate. Did the predicted pose hold up? Could the drug reach cartilage? What do we know about safety during childhood growth?',
      parts: [
        part('summary', 'Candidates', 'Compare the two routes to the final list',
          `Track A contains ${names(f.trackA)}, the drugs that met the paediatric review criteria and kept stable poses. Track B contains ${f.trackB.length} other drugs with stable poses, chosen without using evidence in children.`,
          'Open a Track A drug to compare its simulation with the prescribing information. For Track B, read the limitation beside each drug. The tracks describe how drugs were selected.'),
        part('ages', 'Age and duration', 'Read the limits on use in children',
          `We reviewed all ${report.sub12Total} drugs with labelled use below age ${age}. Some labels cover only a short course. Evidence in adults cannot settle the question of long-term use in children.`,
          'Choose a row to compare the youngest age, treatment duration and warnings. A short course in a child and repeated use in an adult leave different questions open.'),
        part('cartilage', 'Cartilage', 'Consider whether a drug could reach cartilage',
          `The material around cartilage cells carries a negative charge. It may repel the ${report.anionicCount} negatively charged drugs we found. We used size, charge and fat solubility as clues. We did not measure drug levels in cartilage.`,
          'Filter by electrical charge to compare molecules. The cLogP value estimates a preference for fat over water. Neither property measures exposure in cartilage.'),
      ],
      chart: ['Stable poses by group', [['Track A', f.trackA.length], ['Track B', f.trackB.length], ['Known inhibitors', controls.length]]],
      note: 'The controls help interpret the simulation. They are excluded from both lists of new candidates.',
      result: `${names(f.trackA)} merit laboratory testing against both mutant and normal IDH1. Even if a drug blocks the mutant protein, we still need to learn whether it reaches growing cartilage, changes the course of Ollier disease and is safe over years of use. This study makes no treatment recommendation.`,
    },
  }
}
